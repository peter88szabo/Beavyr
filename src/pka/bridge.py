"""Local adapter for MolGpKa; no molecule data leaves this process.

Executed in a disposable job directory by Beavyr, using separately installed
upstream source/checkpoints. No conformer generation or tautomer enumeration.
"""
import json
import math
import os
from pathlib import Path
import sys


def limit_threads(cores):
    cores = max(1, min(4, int(cores)))
    if hasattr(os, "sched_getaffinity"):
        os.sched_setaffinity(0, sorted(os.sched_getaffinity(0))[:cores])
    for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[key] = str(cores)
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    import torch
    torch.set_num_threads(cores)
    torch.set_num_interop_threads(1)


def molecule(request):
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds
    symbols = request["atoms"]
    if not 2 <= len(symbols) <= 400:
        raise ValueError("Use one small molecule (2–400 atoms including hydrogens).")
    if any(s not in {"H", "C", "N", "O", "F", "P", "S", "Cl", "Br", "I"} for s in symbols):
        raise ValueError("These models support ordinary organic molecules; this element is unsupported.")
    rw = Chem.RWMol()
    for i, symbol in enumerate(symbols):
        atom = Chem.Atom(symbol)
        atom.SetFormalCharge(request["charges"][i] or 0)
        atom.SetIntProp("beavyr_index", i)
        atom.SetNoImplicit(True)
        rw.AddAtom(atom)
    orders = {0: Chem.BondType.SINGLE, 1: Chem.BondType.SINGLE,
              2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE, 4: Chem.BondType.AROMATIC}
    for a, b, order in request["bonds"]:
        rw.AddBond(a, b, orders[order])
    mol = rw.GetMol()
    conf = Chem.Conformer(len(symbols))
    conf.Set3D(True)
    for i, xyz in enumerate(request["positions"]):
        conf.SetAtomPosition(i, xyz)
    mol.AddConformer(conf)
    inferred = any(o == 0 for _, _, o in request["bonds"]) or any(c is None for c in request["charges"])
    if inferred:
        # Bond-order perception uses the displayed covalent connectivity and
        # the explicitly supplied total charge. Never silently neutralize.
        rdDetermineBonds.DetermineBondOrders(mol, charge=request["charge"], embedChiral=False)
    Chem.SanitizeMol(mol)
    if len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError("Estimate one connected molecule at a time.")
    if Chem.GetFormalCharge(mol) != request["charge"]:
        raise ValueError("Total charge disagrees with the structure's formal charges.")
    for atom in mol.GetAtoms():
        i = atom.GetIdx()
        known = request["charges"][i]
        if known is not None and known != atom.GetFormalCharge():
            raise ValueError(f"Inferred charge disagrees with known charge at atom {i + 1}.")
        if atom.GetNumRadicalElectrons():
            raise ValueError("Radicals or incomplete valence are unsupported; check bonds and add missing H.")
        atom.SetNoImplicit(False)
    mol.UpdatePropertyCache(strict=True)
    if any(a.GetNumImplicitHs() for a in mol.GetAtoms()):
        raise ValueError("Add missing hydrogens before estimating pKa.")
    for a, b, order in request["bonds"]:
        bond = mol.GetBondBetweenAtoms(a, b)
        # Aromatization may replace a valid explicit Kekule pattern.
        if order and not bond.GetIsAromatic() and int(bond.GetBondTypeAsDouble()) != order:
            raise ValueError("Inferred bond orders disagree with known chemistry.")
    return mol, inferred


def conjugate(mol, hydrogen):
    """Remove exactly the selected H+, preserving all other states and coordinates."""
    from rdkit import Chem
    h = mol.GetAtomWithIdx(hydrogen)
    if h.GetSymbol() != "H" or h.GetDegree() != 1:
        raise ValueError("Select a hydrogen with exactly one covalent bond.")
    donor = h.GetNeighbors()[0].GetIdx()
    rw = Chem.RWMol(mol)
    atom = rw.GetAtomWithIdx(donor)
    atom.SetFormalCharge(atom.GetFormalCharge() - 1)
    atom.SetNoImplicit(True)
    rw.RemoveAtom(hydrogen)
    result = rw.GetMol()
    Chem.SanitizeMol(result)
    if any(a.GetNumRadicalElectrons() for a in result.GetAtoms()):
        raise ValueError("This deprotonation produces unsupported radical chemistry.")
    return result, donor - (hydrogen < donor)


class FastModel:
    def __init__(self, root):
        root = Path(root).resolve()
        if not (root / "models/weight_acid.pth").is_file():
            raise ValueError(f"MolGpKa source/models not found in {root}. Set its path in Backend setup.")
        sys.path.insert(0, str(root / "src"))
        import predict_pka
        import utils.ionization_group as groups
        groups.smarts_file = str(root / "src/utils/smarts_pattern.tsv")
        self.api, self.groups, self.root = predict_pka, groups, root
        self.models = {}

    def target(self, mol, hydrogen):
        # MolGpKa acidic targets are explicit HYDROGEN indices, not heavy atoms.
        if hydrogen in self.groups.get_ionization_aid(mol, "acid"):
            return mol, hydrogen, "acid"
        donor = mol.GetAtomWithIdx(hydrogen).GetNeighbors()[0]
        if donor.GetFormalCharge() == 1:
            base, index = conjugate(mol, hydrogen)
            from rdkit import Chem
            # The legacy base checkpoint fails small-amine sanity checks.
            # Pass the specific conjugate base to chematic-chem's existing
            # group rules instead. Atom maps keep the chosen site identifiable
            # after the writer reorders atoms or suppresses explicit H.
            base.GetAtomWithIdx(index).SetAtomMapNum(1)
            return Chem.MolToSmiles(Chem.RemoveHs(base)), 1, "rule"
        raise ValueError("This selected deprotonation is outside the supported site patterns.")

    def predict(self, target):
        mol, index, kind = target
        if kind not in self.models:
            import torch
            # The published files contain state dictionaries; use the safe
            # weights-only loader instead of upstream's legacy pickle loader.
            model = self.api.GCNNet().to("cpu")
            model.load_state_dict(torch.load(self.root / f"models/weight_{kind}.pth",
                                             map_location="cpu", weights_only=True))
            self.models[kind] = model.eval()
        return float(self.api.model_pred(mol, index, self.models[kind]))


def calculate(request):
    mol, inferred = molecule(request)
    fast = FastModel(request["molgpka"])
    rows, cache = [], {}
    for hydrogen in request["hydrogens"]:
        row = {"hydrogen": hydrogen, "value": None, "error": None, "rule_smiles": None}
        try:
            h = mol.GetAtomWithIdx(hydrogen)
            if h.GetSymbol() != "H" or h.GetDegree() != 1:
                raise ValueError("Select a hydrogen with exactly one covalent bond.")
            donor = h.GetNeighbors()[0].GetIdx()
            if donor not in cache:
                target = fast.target(mol, hydrogen)
                if target[2] == "rule":
                    cache[donor] = (None, target[0])
                else:
                    value = fast.predict(target)
                    if not math.isfinite(value):
                        raise ValueError("The model returned a non-finite prediction.")
                    cache[donor] = (value, None)
            row["value"], row["rule_smiles"] = cache[donor]
        except Exception as error:
            row["error"] = str(error)
        rows.append(row)
    return {"rows": rows, "inferred": inferred, "error": None}


def main():
    request_path, output_path = sys.argv[1:3]
    try:
        request = json.loads(Path(request_path).read_text())
        limit_threads(request["cores"])
        result = calculate(request)
    except Exception as error:
        result = {"rows": [], "inferred": False, "error": f"{type(error).__name__}: {error}"}
    Path(output_path).write_text(json.dumps(result, allow_nan=False))


if __name__ == "__main__":
    main()

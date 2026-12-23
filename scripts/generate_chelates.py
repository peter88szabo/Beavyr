"""Build Beavyr's static chelate library.

Run offline with Python 3.12, RDKit 2026.09.3, NumPy and SciPy. These packages
are only needed to regenerate the Rust data. The geometries are starting points
for editing, not quantum-chemistry results. ETKDG conformers are refined using
MMFF94s (UFF for Tp), soft donor restraints and an implicit metal at the origin."""
from pathlib import Path
import math
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from scipy.optimize import minimize


# name, display name, mode, SMILES, ordered donor indices before H addition
# Order for Mer is centre then terminals, for Square cyclic, for others pick order.
LIGANDS = [
    ("bpy", "2,2'-Bipyridine", "Cis", "n1ccccc1-c2ccccn2", [0, 11]),
    ("acac", "Acetylacetonate", "Cis", "[O-]C(C)=CC(C)=O", [0, 6]),
    ("phen", "1,10-Phenanthroline", "Cis", "c1cnc2c(c1)ccc1cccnc12", [2, 12]),
    ("pzpy", "2-(Pyrazol-1-yl)pyridine", "Cis", "n1ccccc1-n1nccc1", [0, 7]),
    ("impy", "2-(Imidazol-2-yl)pyridine", "Cis", "n1ccccc1-c1ncc[nH]1", [0, 7]),
    ("en", "Ethylenediamine", "Cis", "NCCN", [0, 3]),
    ("ox", "Oxalate", "Cis", "[O-]C(=O)C(=O)[O-]", [0, 5]),
    ("gly", "Glycinate", "Cis", "NCC(=O)[O-]", [0, 4]),
    ("pic", "Picolinate", "Cis", "n1ccccc1C(=O)[O-]", [0, 8]),
    ("dmpe", "1,2-Bis(dimethylphosphino)ethane", "Cis", "CP(C)CCP(C)C", [1, 5]),
    ("tpy", "2,2':6',2''-Terpyridine", "Mer", "n1ccccc1-c1cccc(-c2ccccn2)n1", [17, 0, 16]),
    ("bpp", "2,6-Bis(pyrazol-1-yl)pyridine", "Mer", "n1c(-n2nccc2)cccc1-n1nccc1", [0, 3, 12]),
    ("dipic", "Dipicolinate", "Mer", "n1c(C(=O)[O-])cccc1C(=O)[O-]", [0, 4, 11]),
    ("dien", "Diethylenetriamine", "Mer", "NCCNCCN", [3, 0, 6]),
    ("dien", "Diethylenetriamine", "Fac", "NCCNCCN", [3, 0, 6]),
    ("tacn", "1,4,7-Triazacyclononane", "Fac", "N1CCNCCNCC1", [0, 3, 6]),
    ("Tp", "Hydrotris(pyrazolyl)borate", "Fac", "[BH-](n1nccc1)(n1nccc1)n1nccc1", [2, 7, 12]),
    ("Por", "Porphyrin (porphinato)", "Square", "C1=CC2=CC3=NC(=CC4=CC=C([N-]4)C=C5C=CC(=N5)C=C1[N-]2)C=C3", [5, 12, 18, 21]),
    ("Pc", "Phthalocyanine", "Square", "C12=C3N=C4C5=CC=CC=C5C(=N4)N=C4C5=CC=CC=C5C(=NC5=NC(=NC(=C1C=CC=C2)[N-]3)C1=CC=CC=C51)[N-]4", [11, 39, 23, 32]),
    ("salen", "Salen", "Square", "[O-]c1ccccc1C=NCCN=Cc1ccccc1[O-]", [0, 8, 11, 19]),
    ("cyclam", "Cyclam", "Square", "N1CCNCCCNCCNCCC1", [0, 3, 7, 10]),
]


def targets(key, kind):
    """Approximate donor positions relative to a metal at the origin (Å)."""
    if kind == "Cis":
        angle = math.radians({"acac": 91, "en": 84, "dmpe": 85}.get(key, 81) / 2)
        r = 2.3 if key == "dmpe" else 2.02
        return r * np.array([[math.cos(angle), sign * math.sin(angle), 0] for sign in [1, -1]])
    if kind == "Mer":
        return np.array([[1.96, 0, 0], [0.35, 2.0, 0], [0.35, -2.0, 0]])
    if kind == "Fac":
        return 2.05 * np.eye(3) + 0.1 * (1 - np.eye(3))
    return np.array([[2, 0, 0], [0, 2, 0], [-2, 0, 0], [0, -2, 0]], dtype=float)


def align(xyz, donors, target):
    """Rigid fit, including the choice of direction around the donor line."""
    c = xyz[donors].mean(axis=0)
    pts = xyz - c
    if len(donors) == 2:
        y = pts[donors[0]]
        y = y / np.linalg.norm(y)
        x = pts.mean(axis=0)
        x -= (x @ y) * y
        x /= np.linalg.norm(x)
        rotation = np.array([x, y, np.cross(x, y)]).T
    else:
        u, _, vt = np.linalg.svd(pts[donors].T @ (target - target.mean(axis=0)))
        rotation = u @ vt
    return pts @ rotation + target.mean(axis=0)


def conformers(mol, key, donors, target):
    p = AllChem.ETKDGv3()
    p.randomSeed = 589
    p.numThreads = 1
    p.maxIterations = 60
    p.useRandomCoords = True
    p.useMacrocycleTorsions = False
    p.useMacrocycle14config = False
    bounds = AllChem.GetMoleculeBoundsMatrix(mol)
    for i, a in enumerate(donors):
        for j, b in enumerate(donors[:i]):
            dist = np.linalg.norm(target[i]-target[j])
            lo, hi = sorted((a, b))
            bounds[hi, lo], bounds[lo, hi] = dist-0.18, dist+0.18
    p.SetBoundsMat(bounds)
    count = 3 if key in ("Por", "Pc", "phen") else 10
    ids = AllChem.EmbedMultipleConfs(mol, numConfs=count, params=p)
    return list(ids)


def fit(mol, key, donors, target):
    """Relax ligand bonds with donor anchors and steric space for a centre."""
    ids = conformers(mol, key, donors, target)
    if not ids:
        raise ValueError(f"No conformer for {key}")
    props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94s")
    planar = key in ("bpy", "acac", "phen", "pzpy", "impy", "pic", "ox", "bpp", "tpy", "dipic", "Por", "Pc")
    plane = [a.GetIdx() for a in mol.GetAtoms() if planar and a.GetSymbol() != "H"]
    # Approximate the donor lone-pair direction by the donor's neighbours.
    neighbours, radii = [], []
    for i, d in enumerate(donors):
        atom = mol.GetAtomWithIdx(d)
        r = np.linalg.norm(target[i])
        for a in atom.GetNeighbors():
            bond = (1.01 if a.GetSymbol() == "H" else
                    1.82 if atom.GetSymbol() == "P" else
                    1.29 if atom.GetSymbol() == "O" else
                    1.47 if atom.GetDegree() == 3 else 1.36)
            cosine = 1/3 if atom.GetDegree() == 3 else 0.5
            neighbours.append(a.GetIdx())
            radii.append(math.sqrt(r*r + bond*bond + 2*cosine*r*bond))
    clearance = np.array([2.35 if a.GetSymbol() == "H" else 2.7 for a in mol.GetAtoms()])
    clearance[donors] = 0
    # Keep neighbouring ligands apart when three copies wrap the octahedron.
    # Rotate ligand 1 into ligand 2's frame in a right-handed tris complex.
    h = math.sqrt(0.5)
    frame = np.array([[h, -h, 0.], [h, h, 0.], [0., 0., 1.]])
    turn = np.roll(frame, 1, axis=1) @ frame.T
    sizes = np.array([1.13 if a.GetSymbol() == "H" else 1.65 for a in mol.GetAtoms()])
    contact = sizes[:, None] + sizes[None, :]
    best, energy = None, float("inf")
    for idx in ids:
        ff = (AllChem.MMFFGetMoleculeForceField(mol, props, confId=idx)
              if props else AllChem.UFFGetMoleculeForceField(mol, confId=idx))
        ff.Initialize()
        xyz = align(mol.GetConformer(idx).GetPositions(), donors, target)
        if key in ("Por", "Pc"):
            xyz[:, 2] = 0.
        def objective(v):
            values = v.tolist()
            cost = ff.CalcEnergy(values)
            g = np.asarray(ff.CalcGrad(values)).reshape(-1, 3)
            x = v.reshape(-1, 3)
            cost += 300 * np.sum(x[plane, 2]**2)
            g[plane, 2] += 600 * x[plane, 2]
            delta = x[donors] - target
            cost += 500 * np.sum(delta**2)
            g[donors] += 1000 * delta
            r = np.maximum(1e-8, np.linalg.norm(x, axis=1))
            push = np.minimum(r - clearance, 0.)
            cost += 120 * np.sum(push**2)
            g += 240 * (push/r)[:,None] * x
            diff = r[neighbours] - radii
            cost += 40 * np.sum(diff**2)
            g[neighbours] += 80 * (diff/r[neighbours])[:,None] * x[neighbours]
            if key in ("dmpe", "gly", "en"):
                sep = x[:, None, :] - (x @ turn)[None, :, :]
                distance = np.maximum(1e-8, np.linalg.norm(sep, axis=2))
                overlap = np.minimum(distance - contact, 0.)
                cost += 50 * np.sum(overlap**2)
                force = 100 * (overlap / distance)[:, :, None] * sep
                g += force.sum(axis=1) - force.sum(axis=0) @ turn.T
            return cost, g.ravel()
        result = minimize(objective, xyz.ravel(), jac=True, method="L-BFGS-B", options={"maxiter":500})
        if result.fun < energy:
            energy = result.fun
            best = result.x.reshape(-1, 3)
    if key in ("Por", "Pc"):
        # Average equivalent positions around the conjugated macrocycle.
        # A single Kekulé form otherwise breaks its fourfold symmetry.
        average = np.zeros_like(best)
        for step in range(4):
            angle = math.pi * step / 2
            c, s = math.cos(angle), math.sin(angle)
            xyz = best @ np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
            match = np.argmin(np.linalg.norm(best[:, None] - xyz, axis=2), axis=1)
            assert len(set(match)) == len(xyz)
            assert all(mol.GetAtomWithIdx(i).GetSymbol() == mol.GetAtomWithIdx(int(j)).GetSymbol()
                       for i, j in enumerate(match))
            average += xyz[match] / 4
        best = average
    return best


def generate():
    lines = [
        "//! Idealised metal-bound ligand templates. Generated by scripts/generate_chelates.py.",
        "//! Coordinates in Å relative to the centre. Donor atoms come first.",
        "use super::{Binding, Ligand};", "", "#[rustfmt::skip]",
        "pub(crate) static LIGANDS: &[Ligand] = &[",
    ]
    for key, name, kind, smiles, donors in LIGANDS:
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        xyz = fit(mol, key, donors, targets(key, kind))
        assert np.isfinite(xyz).all() and len(set(donors)) == len(donors)
        order = donors + [i for i in range(len(xyz)) if i not in donors]
        ids = {atom: i for i, atom in enumerate(order)}
        lines.extend([
            "    Ligand {",
            f'        code: "{key}", name: "{name}", binding: Binding::{kind},',
            "        atoms: &[",
        ])
        for i in order:
            atom = mol.GetAtomWithIdx(i)
            x, y, z = [v if abs(v) > 0.000005 else 0 for v in xyz[i]]
            lines.append(f'            ("{atom.GetSymbol()}", [{x:.5f}, {y:.5f}, {z:.5f}], {atom.GetFormalCharge()}),')
        lines.extend(["        ],", "        bonds: &["])
        bonds = []
        for b in mol.GetBonds():
            i, j = ids[b.GetBeginAtomIdx()], ids[b.GetEndAtomIdx()]
            kind = 4 if b.GetIsAromatic() else int(b.GetBondTypeAsDouble())
            bonds.append(f"({i}, {j}, {kind}),")
        for i in range(0, len(bonds), 5):
            lines.append("            " + " ".join(bonds[i:i + 5]))
        lines.extend(["        ],", "    },"])
    lines.append("];")
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1] / "src/molecule_builder/chelate_templates.rs"
    path.write_text(generate(), encoding="utf-8")

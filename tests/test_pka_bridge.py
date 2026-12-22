"""Run with the isolated pKa interpreter; upstream source path is configurable.

These tests exercise the actual pretrained model and chemical atom mapping,
not a substitute predictor. No optimization or conformer search is performed.
"""
import importlib.util
import os
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("pka_bridge", ROOT / "src/pka/bridge.py")
bridge = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bridge)
bridge.limit_threads(1)
from rdkit import Chem


def request(smiles, unknown=False):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    # Fast inference uses connectivity only; no 3D generation is necessary.
    req = {"atoms": [a.GetSymbol() for a in mol.GetAtoms()],
           "positions": [[0., 0., 0.] for _ in mol.GetAtoms()],
           "bonds": [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), 0 if unknown else
                      4 if b.GetIsAromatic() else int(b.GetBondTypeAsDouble())) for b in mol.GetBonds()],
           "charges": [None if unknown else a.GetFormalCharge() for a in mol.GetAtoms()],
           "charge": Chem.GetFormalCharge(mol),
           "hydrogens": [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "H"
                         and a.GetNeighbors()[0].GetSymbol() in {"O", "N", "S"}],
           "molgpka": os.environ.get("BEAVYR_MOLGPKA", str(Path.home() / "Programs/MolGpKa")), "cores": 1}
    return mol, req


class SelectedProtonTests(unittest.TestCase):
    def test_real_predictions_distinguish_acidic_environments(self):
        values = []
        for smiles in ("CC(=O)O", "Oc1ccccc1", "OCC"):
            _, req = request(smiles)
            row = bridge.calculate(req)["rows"][0]
            self.assertIsNone(row["error"])
            values.append(row["value"])
        self.assertTrue(2. < values[0] < 7., values)
        self.assertTrue(7. < values[1] < 12., values)
        self.assertGreater(values[2], values[1] + 2., values)

    def test_neutral_amine_is_not_given_its_conjugate_acid_pka(self):
        _, neutral = request("CN")
        self.assertTrue(all(r["value"] is None for r in bridge.calculate(neutral)["rows"]))
        _, charged = request("C[NH3+]")
        rows = bridge.calculate(charged)["rows"]
        self.assertEqual(len(rows), 3)
        self.assertTrue(all(r["error"] is None for r in rows), rows)
        # The existing Rust chematic-chem library evaluates this mapped base.
        self.assertIn("[NH2:1]", rows[0]["rule_smiles"])
        self.assertEqual(len({r["rule_smiles"] for r in rows}), 1)

    def test_carbon_hydrogens_are_not_assigned_an_oh_prediction(self):
        mol, req = request("CC(=O)O")
        carbon_h = next(a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "H"
                        and a.GetNeighbors()[0].GetSymbol() == "C")
        req["hydrogens"] = [carbon_h] + req["hydrogens"]
        rows = bridge.calculate(req)["rows"]
        self.assertIsNone(rows[0]["value"])
        self.assertIsNotNone(rows[1]["value"])

    def test_inferred_connectivity_matches_typed_input(self):
        _, known = request("CC(=O)O")
        _, unknown = request("CC(=O)O", unknown=True)
        self.assertAlmostEqual(bridge.calculate(known)["rows"][0]["value"],
                               bridge.calculate(unknown)["rows"][0]["value"], places=5)
        self.assertTrue(bridge.calculate(unknown)["inferred"])

    def test_explicit_hydrogen_indices_survive_interleaving(self):
        mol, req = request("CC(=O)O")
        expected = bridge.calculate(req)["rows"][0]["value"]
        order = list(reversed(range(mol.GetNumAtoms())))
        shuffled = Chem.RenumberAtoms(mol, order)
        mapping = {old: new for new, old in enumerate(order)}
        req["atoms"] = [a.GetSymbol() for a in shuffled.GetAtoms()]
        req["charges"] = [a.GetFormalCharge() for a in shuffled.GetAtoms()]
        req["bonds"] = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), int(b.GetBondTypeAsDouble())) for b in shuffled.GetBonds()]
        req["hydrogens"] = [mapping[h] for h in req["hydrogens"]]
        row = bridge.calculate(req)["rows"][0]
        self.assertEqual(row["hydrogen"], req["hydrogens"][0])
        self.assertAlmostEqual(row["value"], expected, places=4)

    def test_invalid_charge_and_missing_h_are_rejected(self):
        _, req = request("CC(=O)O")
        req["charge"] = 1
        with self.assertRaisesRegex(ValueError, "charge"):
            bridge.molecule(req)
        mol = Chem.MolFromSmiles("CC(=O)O")
        req["charge"] = 0
        req["atoms"] = [a.GetSymbol() for a in mol.GetAtoms()]
        req["positions"] = [[0., 0., 0.] for _ in mol.GetAtoms()]
        req["charges"] = [0] * mol.GetNumAtoms()
        req["bonds"] = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), int(b.GetBondTypeAsDouble())) for b in mol.GetBonds()]
        with self.assertRaisesRegex(ValueError, "missing hydrogens|Radicals|valence"):
            bridge.molecule(req)


if __name__ == "__main__":
    unittest.main()

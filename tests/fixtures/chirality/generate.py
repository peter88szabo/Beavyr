"""Regenerate the independent 3D/CIP fixture with RDKit (test tooling only).
Run under taskset -c 0-3 in an environment containing rdkit.
"""
from pathlib import Path
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, rdCIPLabeler

CASES = {
    'alanine_L': 'N[C@@H](C)C(=O)O',
    'alanine_D': 'N[C@H](C)C(=O)O',
    'threonine': 'N[C@@H]([C@H](O)C)C(=O)O',
    'isoleucine': 'N[C@@H]([C@@H](C)CC)C(=O)O',
    'lactic_acid': 'C[C@@H](O)C(=O)O',
    'four_halogens': 'F[C@](Cl)(Br)I',
    'deep_branches': 'C[C@H](CC)CCC',
    'phenyl_alkenyl': 'C[C@H](c1ccccc1)C=C',
    'nitrile_alkenyl': 'C[C@H](C#N)C=C',
    'ring_paths': 'C[C@H]1CCC[C@@H](O)C1',
    'pseudoasymmetric_s': 'C[C@H](O)[C@H](O)[C@H](O)C',
    'pseudoasymmetric_r': 'C[C@H](O)[C@@H](O)[C@H](O)C',
    'tied_stereo_branches': 'C[C@H](O)[C@H](O)[C@@H](O)C',
    'tartaric_acid': 'O=C(O)[C@H](O)[C@@H](O)C(=O)O',
    'imidazole': 'C[C@H](O)c1c[nH]cn1',
    'ammonium': 'C[N@+](CC)(CCC)CCCC',
    'glycine': 'NCC(=O)O',
    'equivalent_methyls': 'CC(O)C',
    'charged_carboxylate': 'N[C@@H](C)C(=O)[O-]',
    'silicon': 'C[Si@](F)(Cl)CC',
}
lines = [f'# RDKit {rdBase.rdkitVersion}; explicit H; ETKDG seed 20261004; accurate CIP labels']
for name, smiles in CASES.items():
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = 20261004
    params.numThreads = 1
    assert AllChem.EmbedMolecule(mol, params) == 0, name
    Chem.AssignAtomChiralTagsFromStructure(mol, replaceExistingTags=True)
    for atom in mol.GetAtoms():
        if atom.HasProp('_CIPCode'):
            atom.ClearProp('_CIPCode')
    rdCIPLabeler.AssignCIPLabels(mol)
    labels = [(a.GetIdx(), a.GetProp('_CIPCode')) for a in mol.GetAtoms() if a.HasProp('_CIPCode')]
    lines += [f'CASE {name}', f'{mol.GetNumAtoms()} {mol.GetNumBonds()} {len(labels)}']
    for atom in mol.GetAtoms():
        p = mol.GetConformer().GetAtomPosition(atom.GetIdx())
        lines.append(f'{atom.GetSymbol()} {p.x:.9f} {p.y:.9f} {p.z:.9f} {atom.GetFormalCharge()}')
    for bond in mol.GetBonds():
        order = 4 if bond.GetIsAromatic() else int(bond.GetBondTypeAsDouble())
        lines.append(f'{bond.GetBeginAtomIdx()} {bond.GetEndAtomIdx()} {order}')
    lines += [f'{i} {label}' for i, label in labels]
Path(__file__).with_name('rdkit_reference.txt').write_text('\n'.join(lines) + '\n')

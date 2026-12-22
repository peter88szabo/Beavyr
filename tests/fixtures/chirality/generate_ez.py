"""Independent E/Z fixtures. RDKit is test tooling only; run with taskset -c 0-3."""
import json
from pathlib import Path
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, rdCIPLabeler
cases=[]
for smiles in ['C/C=C/C','C/C=C\\C','F/C=C/Cl','F/C(Cl)=C(/Br)I',
               'CC/C(CCO)=C(/CC)CCC','N#C/C(c1ccccc1)=C(/F)Cl',
               'C1CCCCC1/C=C/C','C=C','CC(C)=CC']:
    mol=Chem.AddHs(Chem.MolFromSmiles(smiles))
    p=AllChem.ETKDGv3();p.randomSeed=20261004;p.numThreads=1
    assert AllChem.EmbedMolecule(mol,p)==0,smiles
    Chem.AssignStereochemistryFrom3D(mol)
    rdCIPLabeler.AssignCIPLabels(mol)
    expected=[]
    for b in mol.GetBonds():
        if b.HasProp('_CIPCode'):
            value=b.GetProp('_CIPCode')
            # RDKit accurate labels use seqcis/seqtrans for ordinary C=C.
            value={'seqcis':'Z','seqtrans':'E'}.get(value,value)
            if value in ['E','Z']:expected.append([b.GetBeginAtomIdx(),b.GetEndAtomIdx(),value])
    cases.append(dict(smiles=smiles,atoms=[a.GetSymbol() for a in mol.GetAtoms()],
        positions=mol.GetConformer().GetPositions().tolist(),charges=[a.GetFormalCharge() for a in mol.GetAtoms()],
        bonds=[[b.GetBeginAtomIdx(),b.GetEndAtomIdx(),4 if b.GetIsAromatic() else int(b.GetBondTypeAsDouble())] for b in mol.GetBonds()],expected=expected))
Path(__file__).with_name('rdkit_ez.json').write_text(json.dumps(dict(rdkit=rdBase.rdkitVersion,cases=cases),indent=2)+'\n')

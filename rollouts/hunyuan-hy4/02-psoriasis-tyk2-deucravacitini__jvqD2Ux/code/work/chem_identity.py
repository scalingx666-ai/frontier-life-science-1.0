from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator, Descriptors
from rdkit.Chem import rdMolDescriptors as rdmd
import pandas as pd
pub=Chem.SDMolSupplier('raw/deucravacitinib_2d.sdf',removeHs=False)[0]
lig=Chem.MolFromMolFile if False else None
# CCD CIF atom block -> mol
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
d=MMCIF2Dict('raw/LB7.cif')
sym=d['_chem_comp_atom.type_symbol']; names=d['_chem_comp_atom.atom_id']; charge=[x for x in d['_chem_comp_atom.charge']]
b_a=d['_chem_comp_bond.atom_id_1']; b_b=d['_chem_comp_bond.atom_id_2']; b_o=d['_chem_comp_bond.value_order']
rw=Chem.RWMol(); idx={}
for n,s in zip(names,sym):
    a=Chem.Atom(s.strip()); a.SetFormalCharge(0); idx[n]=rw.AddAtom(a)
for x,y,o in zip(b_a,b_b,b_o):
    bt={'SING':Chem.BondType.SINGLE,'DOUB':Chem.BondType.DOUBLE,'TRIP':Chem.BondType.TRIPLE,'AROM':Chem.BondType.AROMATIC}[o]
    rw.AddBond(idx[x],idx[y],bt)
lb=rw.GetMol(); Chem.SanitizeMol(lb)
def strip_iso(m):
    m=Chem.Mol(m)
    for a in m.GetAtoms(): a.SetIsotope(0)
    return m
gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
a=gen.GetFingerprint(strip_iso(pub)); b=gen.GetFingerprint(strip_iso(lb))
from rdkit import DataStructs
print('PubChem SMILES',Chem.MolToSmiles(strip_iso(pub)))
print('CCD    SMILES',Chem.MolToSmiles(strip_iso(lb)))
print('Tanimoto(ECFP4, isotope-stripped)',DataStructs.TanimotoSimilarity(a,b))
print('Formula PubChem',rdmd.CalcMolFormula(strip_iso(pub)),'CCD',rdmd.CalcMolFormula(strip_iso(lb)))
print('MW PubChem',Descriptors.MolWt(strip_iso(pub)),'CCD',Descriptors.MolWt(strip_iso(lb)))
print('PubChem isotopes',[(x.GetSymbol(),x.GetIsotope()) for x in pub.GetAtoms() if x.GetIsotope()])

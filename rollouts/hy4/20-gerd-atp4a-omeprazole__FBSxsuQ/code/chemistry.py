from rdkit.Chem import AllChem
from rdkit import Chem
from rdkit.Chem import Descriptors,rdMolDescriptors,Lipinski
import json
props=json.load(open('/app/data/raw/pubchem_4594_properties.json'))['PropertyTable']['Properties'][0]
sdf=Chem.SDMolSupplier('/app/data/raw/omeprazole_2d.sdf')[0]
m=Chem.MolFromSmiles(props['SMILES'])
print('PubChem title',props['Title'],'CID',props['CID'],'InChIKey',props['InChIKey'])
print('SDF atoms',sdf.GetNumAtoms(),'heavy',sdf.GetNumHeavyAtoms(),'formula',rdMolDescriptors.CalcMolFormula(sdf))
print('SMILES formula',rdMolDescriptors.CalcMolFormula(m),'exactMW',round(Descriptors.ExactMolWt(m),4),'MW',round(Descriptors.MolWt(m),2),'PubChem MW',props['MolecularWeight'])
print('PubChem XLogP',props['XLogP'],'TPSA',props['TPSA'],'HBD',props['HBondDonorCount'],'HBA',props['HBondAcceptorCount'],'rot',props['RotatableBondCount'])
print('RDKit charge',Chem.GetFormalCharge(m),'TPSA',round(rdMolDescriptors.CalcTPSA(m),2),'Crippen logP',round(Chem.Crippen.MolLogP(m),3),'HBD',Lipinski.NumHDonors(m),'HBA',Lipinski.NumHAcceptors(m),'rot',Lipinski.NumRotatableBonds(m),'aromatic rings',rdMolDescriptors.CalcNumAromaticRings(m))
print('canonical SMILES',Chem.MolToSmiles(m))
pats={'sulfoxide_SX3':'[SX3](=O)([#6])[#6]','aromatic_NH':'[nH]','aromatic_N':'[nX2]','methoxy':'[OX2][CH3]','methylene_S':'[CH2][SX3]'}
for name,smarts in pats.items():
 p=Chem.MolFromSmarts(smarts)
 print('substructure',name,'matches',len(m.GetSubstructMatches(p)))
# simple protonation prediction on pyridine-like aromatic N
for name,reaction in [('pyridine_N_protonation','c1cc[n:1]cc1 >> c1cc[nH+:1]cc1')]:
 rxn=Chem.AllChem.ReactionFromSmarts(reaction)
 products=rxn.RunReactants((m,))
 print('predicted protonated products',sum(len(x) for x in products),'distinct product SMILES',len({Chem.MolToSmiles(z) for x in products for z in x}))

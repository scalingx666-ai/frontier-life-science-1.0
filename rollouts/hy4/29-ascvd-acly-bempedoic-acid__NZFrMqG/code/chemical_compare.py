from rdkit import Chem
from rdkit.Chem import rdMolDescriptors, DataStructs
import requests
mols={}
for name,cid in [('parent',10472693),('bempedoyl_CoA',71462327)]:
 m=Chem.SDMolSupplier(f'/app/data/chem/{cid}.sdf',removeHs=False)[0]
 mols[name]=m
 print(name,cid,'formula',rdMolDescriptors.CalcMolFormula(m),'MW',round(rdMolDescriptors.CalcExactMolWt(m),3),'InChIKey',Chem.MolToInchiKey(m),'atoms',m.GetNumHeavyAtoms())
ccd={}
for cc in ['A1JTY','W1K','COA']:
 d=requests.get(f'https://data.rcsb.org/rest/v1/core/chemcomp/{cc}').json()
 smi=d['rcsb_chem_comp_descriptor'].get('SMILES_stereo') or d['rcsb_chem_comp_descriptor']['SMILES']
 m=Chem.MolFromSmiles(smi); mols[cc]=m
 print(cc,d['chem_comp']['name'][:60],'formula',d['chem_comp']['formula'],'MW',d['chem_comp']['formula_weight'],'InChIKey',d['rcsb_chem_comp_descriptor'].get('InChIKey'),'atoms',m.GetNumHeavyAtoms())
for n,m in mols.items():
 fp=Chem.rdMolDescriptors.GetMorganFingerprintAsBitVect(m,2,nBits=2048)
 mols[n]=(m,fp)
print('\nTanimoto (Morgan radius 2):')
for a in mols:
 for b in mols:
  if a<b: print(a,b,round(DataStructs.TanimotoSimilarity(mols[a][1],mols[b][1]),3))
print('\nSubstructure matches (parent skeleton as query, others as targets)')
# Parent exact substructure in CoA conjugate may differ due to thioester; use Murcko-esque flexible match
q=mols['parent'][0]
for n,(m,fp) in mols.items():
 print(n,'parent as substructure',m.HasSubstructMatch(q) if n!='parent' else 'self')

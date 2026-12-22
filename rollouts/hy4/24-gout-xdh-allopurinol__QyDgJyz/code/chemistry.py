import requests,json,pandas as pd
from rdkit import Chem,DataStructs
from rdkit.Chem import AllChem
from rdkit.Chem import rdFMCS,rdMolDescriptors
props=json.load(open('/app/analysis/tables/pubchem_properties.json'))
# add canonical CIDs from explicit ID queries
canonical={'allopurinol':2094,'oxypurinol':4644,'hypoxanthine':790,'xanthine':1188,'uric acid':1175}
for n,cid in canonical.items():
 j=requests.get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/MolecularFormula,MolecularWeight,SMILES,InChIKey,IUPACName/JSON',timeout=30).json()['PropertyTable']['Properties'][0]
 props[n]['canonical_CID']=cid; props[n]['canonical_SMILES']=j['SMILES']; props[n]['canonical_InChIKey']=j['InChIKey']; props[n]['canonical_formula']=j['MolecularFormula']
mols={n:Chem.MolFromSmiles(props[n].get('canonical_SMILES',props[n]['SMILES'])) for n in props}
fps={n:Chem.AllChem.GetMorganGenerator(radius=2).GetFingerprint(m) for n,m in mols.items()}
print('IDENTITY TABLE')
for n,p in props.items(): print(n,'CID',p['CID'],'canonicalCID',p.get('canonical_CID'),'formula',p['MolecularFormula'],'InChIKey',p['InChIKey'],'heavy atoms',mols[n].GetNumHeavyAtoms())
print('\nPAIRWISE')
for a,b in [('allopurinol','hypoxanthine'),('oxypurinol','xanthine'),('oxypurinol','uric acid'),('allopurinol','oxypurinol'),('hypoxanthine','xanthine'),('xanthine','uric acid'),('allopurinol','uric acid')]:
 res=rdFMCS.FindMCS([mols[a],mols[b]])
 print(a,b,'formula_same',props[a]['MolecularFormula']==props[b]['MolecularFormula'],'InChIKey_same',props[a]['InChIKey']==props[b]['InChIKey'],'ECFP4_Tanimoto',round(DataStructs.TanimotoSimilarity(fps[a],fps[b]),3),'MCS_atoms',res.numAtoms,'MCS_bonds',res.numBonds)
# PDB ligand InChIKeys
pdbkeys={'141':'HXNFUBHNUDHIGC-UHFFFAOYSA-N','A1BD4':'OFCNXPDARWKPPY-UHFFFAOYSA-N','HPA':'FDGQSTZJBFJUBT-UHFFFAOYSA-N','XAN':'LRFVTYWOQMYALW-UHFFFAOYSA-N','URC':'LEHOTFFKMJEONL-UHFFFAOYSA-N'}
print('\nPDB to PubChem InChIKey matches')
for c,k in pdbkeys.items():
 print(c,k,[n for n,p in props.items() if p['InChIKey']==k])

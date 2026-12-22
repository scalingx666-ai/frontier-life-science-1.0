import json,pandas as pd,numpy as np
from rdkit import Chem,DataStructs
from rdkit.Chem import rdFingerprintGenerator,Descriptors
chem=json.load(open('/app/data/pubchem_beclo.json'))['PropertyTable']['Properties']
refs={x['CID']:Chem.MolFromSmiles(x['SMILES']) for x in chem}
gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
refs_fp={k:gen.GetFingerprint(v) for k,v in refs.items()}
rows=json.load(open('human_NOS2_pdb_ligands.json'))
out=[]
for r in rows:
 m=Chem.MolFromSmiles(r['smiles']) if r['smiles'] else None
 if m:
  f=gen.GetFingerprint(m)
  sims={str(k):DataStructs.TanimotoSimilarity(f,v) for k,v in refs_fp.items()}
  mw=Descriptors.MolWt(m)
 else: sims={k:np.nan for k in refs_fp};mw=np.nan
 out.append({**r,'MW':mw,'sim_20469':sims['20469'],'sim_21700':sims['21700']})
df=pd.DataFrame(out)
print('unique ligands',df.comp.nunique(),'total ligand instances',len(df))
for k in ['sim_20469','sim_21700']:
 x=df.dropna(subset=[k]).sort_values(k,ascending=False)
 print('\nTOP',k)
 print(x[['pdb','comp','name','formula','MW',k]].drop_duplicates('comp').head(15).to_string(index=False,float_format=lambda y:f'{y:.4g}'))
 print('max',x[k].max(),'median',x[k].median())
df.to_csv('NOS2_pdb_ligand_similarity.csv',index=False)

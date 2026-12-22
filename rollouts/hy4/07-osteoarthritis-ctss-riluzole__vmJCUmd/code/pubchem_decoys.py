import requests,numpy as np,pandas as pd,time,os
from rdkit import Chem
from rdkit.Chem import Descriptors,Crippen,AllChem
s=requests.Session()
props='MolecularWeight,HeavyAtomCount,XLogP,RotatableBondCount,TPSA,HBondDonorCount,HBondAcceptorCount,ConnectivitySMILES'
r=s.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/5070/property/'+props+'/JSON',timeout=60).json()['PropertyTable']['Properties'][0]
print('riluzole properties',r)
rng=np.random.default_rng(20261220); cids=rng.choice(np.arange(1000,200000),size=3000,replace=False)
rows=[]
for i in range(0,len(cids),100):
    batch=','.join(map(str,cids[i:i+100]))
    try:
        j=s.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/'+batch+'/property/'+props+'/JSON',timeout=120).json()
        rows+=j['PropertyTable']['Properties']
    except Exception as e: print('batch fail',i,repr(e))
    time.sleep(.2)
D=pd.DataFrame(rows).drop_duplicates('CID')
print('retrieved',len(D),'records')
# compute RDKit descriptors for consistency, select compounds matched to riluzole size and lipophilicity
D['SMILES']=D.ConnectivitySMILES
D=D.dropna(subset=['SMILES']).copy()
vals=[]
for _,row in D.iterrows():
    m=Chem.MolFromSmiles(row.SMILES)
    if m is None: vals.append((np.nan,np.nan,np.nan)); continue
    vals.append((Descriptors.MolWt(m),Crippen.MolLogP(m),Descriptors.NumRotatableBonds(m)))
D[['rdMW','rdLogP','rdRot']]=pd.DataFrame(vals,index=D.index)
sel=D[(D.rdMW.between(200,280))&(D.rdLogP.between(1.5,4.2))&(D.rdRot<=4)&(D.HeavyAtomCount.between(13,18))].copy()
sel=sel.sort_values('CID').head(50)
print('selected decoys',len(sel),'MW',sel.rdMW.describe().round(2).to_dict())
# generate 3D conformers and write multi-SDF
ms=[]
for _,row in sel.iterrows():
    m=Chem.AddHs(Chem.MolFromSmiles(row.SMILES));
    if AllChem.EmbedMolecule(m,randomSeed=int(row.CID))!=0: continue
    AllChem.MMFFOptimizeMolecule(m); m.SetProp('_Name','CID'+str(row.CID)); ms.append(m)
w=Chem.SDWriter('dock/decoys.sdf')
for m in ms: w.write(m)
w.close(); sel[['CID','SMILES','rdMW','rdLogP','rdRot']].to_csv('dock/decoys.csv',index=False)
print('3D mols',len(ms),'riluzole RDKit MW',Descriptors.MolWt(Chem.MolFromSmiles(r['ConnectivitySMILES'])),'logP',Crippen.MolLogP(Chem.MolFromSmiles(r['ConnectivitySMILES'])),'heavy',Chem.MolFromSmiles(r['ConnectivitySMILES']).GetNumHeavyAtoms())

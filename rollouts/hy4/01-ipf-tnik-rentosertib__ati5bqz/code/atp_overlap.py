"""Steric overlap of rentosertib (8ZML) with ATP-site adenosine (8WM0) after C-alpha alignment."""
import numpy as np,pandas as pd
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial.distance import cdist
D='/app/data'
def atoms(pdb):
    d=MMCIF2Dict(f'{D}/{pdb}.cif')
    A=pd.DataFrame({k.replace('_atom_site.',''):v for k,v in d.items() if k.startswith('_atom_site.')})
    for c in ['Cartn_x','Cartn_y','Cartn_z','auth_seq_id']: A[c]=pd.to_numeric(A[c],errors='coerce')
    A=A[A.pdbx_PDB_model_num.astype(str)=='1']; A['coord']=list(A[['Cartn_x','Cartn_y','Cartn_z']].values.astype(float)); return A,d
A0,_=atoms('8ZML');A1,d1=atoms('8WM0')
def ca(A,ch):
    x=A[(A.group_PDB=='ATOM')&(A.label_atom_id=='CA')&(A.label_alt_id.isin(['.','?','A']))&(A.auth_asym_id==ch)]
    return x.drop_duplicates('auth_seq_id').set_index('auth_seq_id')['coord']
ref=ca(A0,'A');mob=ca(A1,'A');common=[i for i in ref.index if i in mob.index]
P=np.vstack(ref.loc[common].values);Q=np.vstack(mob.loc[common].values)
Pc=Q-Q.mean(0);Qc=P-P.mean(0);U,S,Vt=np.linalg.svd(Pc.T@Qc);ds=np.sign(np.linalg.det(U@Vt))
R=U@np.diag([1,1,ds])@Vt;t=P.mean(0)-Q.mean(0)@R;tr=lambda v:v@R+t
rent=np.vstack(A0[(A0.label_comp_id=='A1D8H')&(A0.auth_asym_id=='A')].coord.values)
adn=np.vstack(A1[(A1.label_comp_id=='ADN')&(A1.auth_asym_id=='A')].coord.values)
dm=cdist(rent,tr(adn))
print('8WM0 ADN chem_comp name:',[x for x in d1['_chem_comp.name'] if 'ADENOSINE' in x.upper()][:3])
print('CA alignment n=',len(common),'RMSD=',round(np.sqrt(((Q@R+t-P)**2).sum(1).mean()),2),'A')
print('ADN atoms',len(adn),'rentosertib heavy atoms',len(rent))
for cut in [1.0,1.5,2.0,2.5,3.0,3.5]:print(f'  atom pairs <{cut} A (steric clash): {(dm<cut).sum()}')
print('  minimum heavy-atom distance',round(dm.min(),2),'A')
print('  centroid distance',round(np.linalg.norm(rent.mean(0)-tr(adn).mean(0)),2),'A')

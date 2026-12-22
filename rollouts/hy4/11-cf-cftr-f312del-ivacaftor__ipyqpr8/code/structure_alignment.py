import numpy as np, pandas as pd
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
AA={'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'}
def load(pdb):
 d=MMCIF2Dict(f'/app/data/raw/cif/{pdb}.cif')
 keys=[k for k in d if k.startswith('_atom_site.')]
 cols=[k[11:] for k in keys]
 a=pd.DataFrame({c:np.array(d[k],dtype=object) for c,k in zip(cols,keys)})
 for c in ['Cartn_x','Cartn_y','Cartn_z','auth_seq_id']: a[c]=pd.to_numeric(a[c],errors='coerce')
 a['xyz']=list(np.column_stack([a.Cartn_x,a.Cartn_y,a.Cartn_z]))
 return a
def kabsch(X,Y):
 Xc=X-X.mean(0); Yc=Y-Y.mean(0)
 U,S,Vt=np.linalg.svd(Xc.T@Yc)
 d=np.sign(np.linalg.det(U@Vt)); D=np.diag([1,1,d]); R=U@D@Vt
 return R,Y.mean(0)-X.mean(0)@R
ref=load('6O2P')
refca=ref[(ref.label_asym_id=='A')&(ref.label_atom_id=='CA')&(ref.label_comp_id.isin(AA))&(ref.auth_seq_id<508)]
refmap={int(r.auth_seq_id):r.xyz for _,r in refca.iterrows()}
for pdb,lig in [('6O1V','LJP'),('8EIQ','VX7')]:
 a=load(pdb); ca=a[(a.label_asym_id=='A')&(a.label_atom_id=='CA')&(a.label_comp_id.isin(AA))&(a.auth_seq_id<508)]
 common=sorted(set(int(x) for x in ca.auth_seq_id)&set(refmap))
 X=np.array([r.xyz for _,r in ca.iterrows() if int(r.auth_seq_id) in common])
 Y=np.array([refmap[i] for i in common])
 # X order follows dataframe; rebuild Y same order
 common_in_order=[int(r.auth_seq_id) for _,r in ca.iterrows() if int(r.auth_seq_id) in common]
 Y=np.array([refmap[i] for i in common_in_order])
 R,t=kabsch(X,Y); rmsd=np.sqrt(np.mean(np.sum((X@R+t-Y)**2,axis=1)))
 L1=np.array((a[a.label_comp_id=='VX7'] if pdb=='6O2P' else a[a.label_comp_id==lig]).xyz.tolist())@R+t
 L2=np.array(ref[ref.label_comp_id=='VX7'].xyz.tolist())
 print(pdb,'common CA',len(common),'alignment RMSD to 6O2P',round(rmsd,3),'Å')
 print(' ligand centroid distance after align',round(np.linalg.norm(L1.mean(0)-L2.mean(0)),3),'Å; min ligand-atom distance',round(np.min(np.linalg.norm(L1[:,None,:]-L2[None,:,:],axis=2)),3),'Å')
 F=np.array(a[(a.label_comp_id=='PHE')&(a.auth_seq_id==312)&(a.label_asym_id=='A')].xyz.tolist())@R+t
 F2=np.array(ref[(ref.label_comp_id=='PHE')&(ref.auth_seq_id==312)&(ref.label_asym_id=='A')].xyz.tolist())
 print(' F312 centroid distance after align',round(np.linalg.norm(F.mean(0)-F2.mean(0)),3),'Å')

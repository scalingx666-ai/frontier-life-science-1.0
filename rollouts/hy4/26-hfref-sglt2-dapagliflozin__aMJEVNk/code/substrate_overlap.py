import gemmi,numpy as np
D='/app/analysis/data'
def ca(p):
 st=gemmi.read_structure(f'{D}/{p}.cif.gz');st.setup_entities()
 return {r.seqid.num:np.array([a.pos.x,a.pos.y,a.pos.z]) for r in st[0]['A'] if r.het_flag!='H' for a in r if a.name=='CA'}
def lig(p,name):
 st=gemmi.read_structure(f'{D}/{p}.cif.gz');st.setup_entities()
 return np.array([np.array([a.pos.x,a.pos.y,a.pos.z]) for ch in st[0] for r in ch if r.name==name for a in r])
C8=ca('8HEZ');L8=lig('8HEZ','LE6')
for p,name,label in [('7YNJ','GYP','AMG occluded'),('9KKQ','A1EFW','glucose analog occluded'),('9KMN','A1EFW','glucose analog inward')]:
 C=ca(p);common=sorted(set(C)&set(C8));X=np.array([C8[k] for k in common]);Y=np.array([C[k] for k in common])
 xc,yc=X.mean(0),Y.mean(0);U,S,Vt=np.linalg.svd((Y-yc).T@(X-xc));det=np.linalg.det(U@Vt);R=U@np.diag([1,1,det])@Vt
 Y2=(Y-yc)@R+xc;rmsd=np.sqrt(np.mean(np.sum((Y2-X)**2,axis=1)))
 L=lig(p,name);L2=(L-yc)@R+xc
 dmin=np.min(np.linalg.norm(L8[:,None,:]-L2[None,:,:],axis=2));dc=np.linalg.norm(L8.mean(0)-L2.mean(0))
 print(p,label,'CA pairs',len(common),'RMSD',round(rmsd,2),'A','centroid separation',round(dc,2),'A','min atom separation',round(dmin,2),'A','substrate atoms',len(L2))

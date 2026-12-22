import gemmi, numpy as np
from collections import deque
from scipy.spatial import cKDTree
from membrane_axis import axis, ca as get_ca
D='/app/analysis/data'
rad={'C':1.70,'N':1.55,'O':1.52,'S':1.80,'CL':1.75,'P':1.80}
cases=[('8HEZ','LE6'),('7VSI','7R3'),('8HDH','L3R'),('8HG7','LFL'),('8HB0','KZ3'),('8HIN','LN9'),('7YNJ','GYP'),('9KKQ','A1EFW'),('9KMN','A1EFW'),('7YNK',None)]
# reference substrate-site centroid from 8HEZ LE6 coordinates transformed using a protein alignment for apo
ref_lig=np.array([np.array([a.pos.x,a.pos.y,a.pos.z]) for r in gemmi.read_structure(D+'/8HEZ.cif.gz')[0]['A'] if r.name=='LE6' for a in r]).mean(0)
def atoms(p):
 st=gemmi.read_structure(f'{D}/{p}.cif.gz'); st.setup_entities()
 out=[]
 for ch in st[0]:
  if ch.name not in ('A','B'):continue
  for r in ch:
   if r.het_flag=='H':continue
   for at in r:
    el=at.element.name.upper()
    if el in ('H','D'):continue
    out.append((np.array([at.pos.x,at.pos.y,at.pos.z]),rad.get(el,1.7)))
 return np.array([x[0] for x in out]),np.array([x[1] for x in out])
def ligand(p,lig):
 st=gemmi.read_structure(f'{D}/{p}.cif.gz'); st.setup_entities()
 return np.array([np.array([a.pos.x,a.pos.y,a.pos.z]) for ch in st[0] for r in ch if r.name==lig for a in r])
# Choose two in-plane basis vectors orthogonal to n
def basis(n):
 a=np.array([1.,0,0]); a-=n*(a@n); a/=np.linalg.norm(a); b=np.cross(n,a); return a,b

def flood(p,lig,probe=1.0,cyl=12,step=0.75,zlim=22):
 A,R=atoms(p); ca=get_ca(p); n=axis(ca)[0]; u,v=basis(n)
 if lig: o=ligand(p,lig).mean(0)
 else:
  # Kabsch align 7YNK CA to 8HEZ CA, then transform ref ligand centroid into 7YNK frame (8HEZ -> 7YNK)
  c2=get_ca('8HEZ'); common=sorted(set(ca)&set(c2)); X=np.array([c2[k] for k in common]); Y=np.array([ca[k] for k in common])
  xc,yc=X.mean(0),Y.mean(0); U,S,Vt=np.linalg.svd((X-xc).T@(Y-yc)); d=np.linalg.det(U@Vt); Rot=U@np.diag([1,1,d])@Vt
  o=(ref_lig-xc)@Rot+yc
 # local coordinates (u,v,n)
 q=(A-o)@np.stack([u,v,n],axis=1)
 zz=np.arange(-zlim,zlim+step/2,step); xx=np.arange(-cyl,cyl+step/2,step)
 X,Y,Z=np.meshgrid(xx,xx,zz,indexing='ij'); G=np.stack([X.ravel(),Y.ravel(),Z.ravel()],axis=1)
 # obstacle by nearest atom in local coords
 rr=R+probe
 tree=cKDTree(q)
 occ=np.zeros(len(G),bool)
 for idx,neigh in enumerate(tree.query_ball_point(G,r=rr.max())):
  if neigh:
   occ[idx]=np.any(np.sum((G[idx]-q[neigh])**2,axis=1)<rr[neigh]**2)
 shape=(len(xx),len(xx),len(zz)); occ=occ.reshape(shape)
 i0=j0=np.argmin(np.abs(xx)); k0=np.argmin(np.abs(zz))
 start=(i0,j0,k0)
 # force small central sphere free, representing ligand volume; don't remove actual protein clashes
 occ[np.sqrt((X)**2+(Y)**2+(Z)**2)<1.8]=False
 if occ[start]: return {'start_blocked':True}
 seen=np.zeros(shape,bool); dq=deque([start]); seen[start]=True
 while dq:
  i,j,k=dq.popleft()
  for di,dj,dk in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)):
   a,b,c=i+di,j+dj,k+dk
   if 0<=a<shape[0] and 0<=b<shape[1] and 0<=c<shape[2] and not occ[a,b,c] and not seen[a,b,c]:
    seen[a,b,c]=True;dq.append((a,b,c))
 ext=seen[:,:,-1].sum(); cyt=seen[:,:,0].sum()
 return dict(ext=int(ext),cyt=int(cyt),nfree=int((~occ).sum()),nseen=int(seen.sum()))
for probe,cyl in [(1.0,12),(1.2,12),(1.4,12),(1.0,10),(1.0,14)]:
 print('\nprobe',probe,'cyl',cyl)
 for p,lig in cases:
  z=flood(p,lig,probe,cyl); print(p,lig or 'apo-site',z)

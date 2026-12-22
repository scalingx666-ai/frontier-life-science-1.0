import gemmi, numpy as np
from scipy.spatial import cKDTree
D='/app/analysis/data'
extra=[(1,22),(86,93),(167,173),(218,275),(332,375),(447,451),(506,523),(671,672)]
cyto=[(45,63),(115,136),(296,309),(407,424),(478,482),(548,651)]
rad={'C':1.70,'N':1.55,'O':1.52,'S':1.80,'CL':1.75,'P':1.80}
def get(p):
 st=gemmi.read_structure(f'{D}/{p}.cif.gz'); st.setup_entities()
 ca={}; atoms=[]; ligs={}
 for ch in st[0]:
  if ch.name not in ('A','B'): continue
  for r in ch:
   for at in r:
    el=at.element.name.upper()
    if el in ('H','D'): continue
    pos=np.array([at.pos.x,at.pos.y,at.pos.z]); rr=rad.get(el,1.7)
    if r.het_flag=='H': ligs.setdefault(r.name,[]).append((pos,rr,at.name))
    else:
     atoms.append((pos,rr))
     if at.name=='CA': ca[r.seqid.num]=pos
 return ca,atoms,ligs
from membrane_axis import axis as membrane_axis
def sphere(n):
 i=np.arange(n)+0.5; z=1-2*i/n; th=np.pi*(1+5**0.5)*i; r=np.sqrt(1-z*z)
 return np.stack([r*np.cos(th),r*np.sin(th),z],axis=1)
S=sphere(240)
for p,lig in [('8HEZ','LE6'),('7VSI','7R3'),('8HDH','L3R'),('8HG7','LFL'),('8HB0','KZ3'),('8HIN','LN9'),('7YNJ','GYP'),('9KKQ','A1EFW'),('9KMN','A1EFW')]:
 ca,atoms,ligs=get(p); A=np.array([a[0] for a in atoms]); R=np.array([a[1] for a in atoms])+1.4
 tree=cKDTree(A); n=membrane_axis(ca)[0]
 L=np.array([x[0] for x in ligs[lig]]); LR=np.array([x[1] for x in ligs[lig]])+1.4
 pts=L[:,None,:]+LR[:,None,None]*S[None,:,:]
 neigh=tree.query_ball_point(pts.reshape(-1,3),r=R.max())
 occ=[]
 for k,idx in enumerate(neigh):
  q=pts.reshape(-1,3)[k]
  occ.append(any(np.linalg.norm(A[j]-q)<R[j] for j in idx))
 occ=np.array(occ).reshape(len(L),len(S))
 frac=np.mean(~occ)
 # direction of exposed sphere point relative to atom, classified along membrane axis
 disp=(pts-L[:,None,:]); disp/=np.linalg.norm(disp,axis=2,keepdims=True)
 proj=disp@n
 ext=np.mean(~occ & (proj>0.3)); cyt=np.mean(~occ & (proj<-0.3)); side=np.mean(~occ & (np.abs(proj)<=0.3))
 # approximate SASA via sphere point fraction times total ligand sphere area
 area=np.sum((~occ)*(4*np.pi*LR[:,None]**2/len(S)))
 print(p,lig,'axis',np.round(n,2),'SASA',round(area,1),'A2','atom-point exposure',round(frac,3),'ext',round(ext,3),'cyto',round(cyt,3),'side',round(side,3))

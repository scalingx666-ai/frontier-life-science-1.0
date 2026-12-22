import gemmi, numpy as np, json, math
from scipy.spatial.transform import Rotation
from membrane_axis import axis as membrane_axis
D='/app/analysis/data'
extra=[(1,22),(86,93),(167,173),(218,275),(332,375),(447,451),(506,523),(671,672)]
cyto=[(45,63),(115,136),(296,309),(407,424),(478,482),(548,651)]
tms=[(23,44),(64,85),(94,114),(137,166),(174,195),(196,217),(276,295),(310,331),(376,406),(425,446),(452,477),(483,505),(524,547),(652,670)]
tmnums=set(n for a,b in tms for n in range(a,b+1))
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
    pos=np.array([at.pos.x,at.pos.y,at.pos.z])
    if r.het_flag=='H':
     ligs.setdefault(r.name,[]).append(pos)
    else:
     atoms.append((pos,rad.get(el,1.7)+1.4))
     if at.name=='CA': ca[r.seqid.num]=pos
 return ca,np.array([x[0] for x in atoms]),np.array([x[1] for x in atoms]),ligs
def center(ca,ranges):
 v=np.array([ca[n] for a,b in ranges for n in range(a,b+1) if n in ca])
 return v.mean(0),len(v)
def fibonacci(n):
 i=np.arange(n)+0.5; phi=np.arccos(1-2*i/n); theta=np.pi*(1+5**0.5)*i
 return np.stack([np.sin(phi)*np.cos(theta),np.sin(phi)*np.sin(theta),np.cos(phi)],axis=1)
def open_rays(origin,atoms,radii,directions,tmax=30):
 d=directions; rel=atoms-origin
 t=rel@d.T # atoms x dirs
 perp2=np.sum(rel**2,axis=1)[:,None]-t**2
 hit=(t>0)&(t<tmax)&(perp2<radii[:,None]**2)
 return np.mean(~np.any(hit,axis=0)), np.sum(~np.any(hit,axis=0)),len(d)
for p,lig in [('8HEZ','LE6'),('7VSI','7R3'),('8HDH','L3R'),('8HG7','LFL'),('8HB0','KZ3'),('8HIN','LN9'),('7YNJ','GYP'),('9KKQ','A1EFW'),('9KMN','A1EFW')]:
 ca,A,R,ligs=get(p)
 ce,ne=center(ca,extra); cc,nc=center(ca,cyto); n=membrane_axis(ca)[0]
 o=np.mean(ligs[lig],axis=0)
 dirs=fibonacci(2000)
 ext=dirs[dirs@n>0.3]; cyt=dirs[dirs@n<-0.3]
 fe,oe,te=open_rays(o,A,R,ext); fc,oc,tc=open_rays(o,A,R,cyt)
 print(p,lig,'topo centers',ne,nc,'axis sep(A)',round(np.linalg.norm(ce-cc),1),'axis',np.round(n,2),'lig-to-prot min',round(np.min(np.linalg.norm(A-o,axis=1)),2),
       'ext open fraction',round(fe,3),f'({oe}/{te})','cyto',round(fc,3),f'({oc}/{tc})')

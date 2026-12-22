import gemmi,numpy as np
from scipy.spatial import cKDTree
D='/app/analysis/data'
m=gemmi.read_ccp4_map(f'{D}/emd_34705.map.gz',setup=True);g=m.grid
st=gemmi.read_structure(f'{D}/8HEZ.cif.gz');st.setup_entities()
lig=[];prot=[]
for ch in st[0]:
 if ch.name not in ('A','B'):continue
 for r in ch:
  for a in r:
   p=np.array([a.pos.x,a.pos.y,a.pos.z])
   if r.name=='LE6':lig.append((a.name,p))
   elif r.het_flag!='H':prot.append(p)
ligv=np.array([g.interpolate_value(gemmi.Position(*p)) for n,p in lig])
protv=np.array([g.interpolate_value(gemmi.Position(*p)) for p in prot])
# random solvent points at least 4 A from any modeled atom; uniformly within map cell
allatoms=np.array([p for n,p in lig]+list(prot))
tree=cKDTree(allatoms);rng=np.random.default_rng(42);ctrl=[]
while len(ctrl)<1000:
 pts=rng.uniform(2,130.8,size=(2000,3))
 keep=pts[tree.query(pts)[0]>4]
 ctrl.extend([g.interpolate_value(gemmi.Position(*p)) for p in keep])
ctrl=np.array(ctrl[:1000])
thr=0.0311
print('map voxel A',g.unit_cell.a/g.nu,'contour',thr)
print('ligand atoms',len(ligv),'mean',round(ligv.mean(),4),'median',round(np.median(ligv),4),'min',round(ligv.min(),4),'max',round(ligv.max(),4),'fraction>contour',round(np.mean(ligv>thr),3))
print('protein atoms',len(protv),'mean',round(protv.mean(),4),'median',round(np.median(protv),4),'fraction>contour',round(np.mean(protv>thr),3))
print('solvent controls',len(ctrl),'mean',round(ctrl.mean(),4),'median',round(np.median(ctrl),4),'fraction>contour',round(np.mean(ctrl>thr),3))
from scipy.stats import mannwhitneyu
print('ligand vs solvent MWU',mannwhitneyu(ligv,ctrl,alternative='greater'))
print('per-atom density:')
for (n,p),v in zip(lig,ligv):print(n,round(v,4))

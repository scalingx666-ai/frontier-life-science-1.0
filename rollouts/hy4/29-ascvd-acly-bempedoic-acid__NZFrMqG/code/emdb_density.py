import gemmi,numpy as np
from scipy.stats import mannwhitneyu
m=gemmi.read_ccp4_map('/app/data/structures/maps/emd_53847.map');m.setup(np.nan,gemmi.MapSetup.ReorderOnly);g=m.grid
arr=np.asarray(g.array);print('shape',arr.shape,'mean',arr.mean(),'std',arr.std(),'min',arr.min(),'max',arr.max(),'q99.9',np.quantile(arr,.999))
s=gemmi.read_structure('/app/data/structures/9R90.cif');s.setup_entities()
lig=np.array([[a.pos.x,a.pos.y,a.pos.z] for c in s[0] for r in c if r.name=='W1K' for a in r])
prot=np.array([[a.pos.x,a.pos.y,a.pos.z] for c in s[0] for r in c if r.het_flag=='A' for a in r if a.name=='CA'])
def vals(X):return np.array([g.interpolate_value(gemmi.Position(*p)) for p in X])
lv=vals(lig);pv=vals(prot)
print('W1K modeled atoms n',len(lig),'density mean',lv.mean(),'median',np.median(lv),'min',lv.min(),'max',lv.max())
print('protein CA density mean',pv.mean(),'median',np.median(pv))
center=lig.mean(0);rng=np.random.default_rng(0)
v=rng.normal(size=(2000,3));v/=np.linalg.norm(v,axis=1)[:,None];rad=rng.uniform(3,12,(2000,1));bg=center+v*rad
bv=vals(bg)
print('local background (3-12A from ligand center) mean',bv.mean(),'median',np.median(bv),'q95',np.quantile(bv,.95))
print('W1K > local background MWU p',mannwhitneyu(lv,bv,alternative='greater').pvalue,'AUC',mannwhitneyu(lv,bv,alternative='greater').statistic/(len(lv)*len(bv)))

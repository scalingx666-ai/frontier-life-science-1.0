exec(open('analysis/GSE261239_analysis.py').read().split('# omnibus paired t-test')[0])
from scipy import stats
key_ens=sym.index[sym=='HRH1'][0]
a=meta.index[meta.group=='allergic']; n=meta.index[meta.group=='nonallergic']
dA=D.loc[a,key_ens].dropna(); dN=D.loc[n,key_ens].dropna()
t,p=stats.ttest_ind(dA,dN,equal_var=False)
rng=np.random.default_rng(7); vals=np.r_[dA.values,dN.values]; labels=np.r_[np.ones(len(dA)),np.zeros(len(dN))]
null=[]
for _ in range(20000):
 q=rng.permutation(vals); null.append(q[:len(dA)].mean()-q[len(dA):].mean())
perm=(np.abs(null)>=abs(dA.mean()-dN.mean())).mean()
print('HRH1 ENSG',key_ens,'paired diff allergic mean',dA.mean().round(3),'sd',dA.std().round(3),'n',len(dA))
print('HRH1 paired diff nonallergic mean',dN.mean().round(3),'sd',dN.std().round(3),'n',len(dN))
print('difference-in-differences',round(dA.mean()-dN.mean(),3),'Welch t',round(t,3),'p',p,'permutation |diff| p',perm)
# baseline normalized expression and allergen expression (log2 normalized +0.5)
base=samples[(samples.visit=='N1')].set_index('individual')['sample_id']
chall=samples[(samples.visit=='N2')].set_index('individual')['sample_id']
print('baseline log2 normalized expression allergic/nonallergic mean',round(Y.loc[key_ens,base.loc[a]].mean(),3),round(Y.loc[key_ens,base.loc[n]].mean(),3))
print('challenge log2 normalized expression allergic/nonallergic mean',round(Y.loc[key_ens,chall.loc[a]].mean(),3),round(Y.loc[key_ens,chall.loc[n]].mean(),3))
print('raw HRH1 counts (baseline/challenge)')
for ind in D.index:
 print(ind,meta.loc[ind,'group'],meta.loc[ind,'time point'],int(X.loc[key_ens,base[ind]]),int(X.loc[key_ens,chall[ind]]),'paired log2 diff',round(D.loc[ind,key_ens],3))
# genome-wide DiD Welch statistic and rank of HRH1
Aarr=D.loc[a].to_numpy(); Narr=D.loc[n].to_numpy()
res=stats.ttest_ind(Aarr,Narr,axis=0,equal_var=False,nan_policy='omit')
p=np.nan_to_num(res.pvalue,nan=1.0); diff=np.nanmean(Aarr,axis=0)-np.nanmean(Narr,axis=0)
valid=(np.isfinite(Aarr).sum(0)==len(a))&(np.isfinite(Narr).sum(0)==len(n))&(np.nanstd(Aarr,axis=0)>0)
q=np.ones(len(p)); q[valid]=stats.false_discovery_control(p[valid],method='bh') if hasattr(stats,'false_discovery_control') else np.nan
rank=(np.abs(diff[valid])>=abs(diff[D.columns.get_loc(key_ens)])).mean()
print('genome-wide valid genes',valid.sum(),'HRH1 DiD p',p[D.columns.get_loc(key_ens)],'q',q[D.columns.get_loc(key_ens)],'abs-effect percentile',round(100*(1-rank),1))
print('genes with q<0.05',int((q<0.05).sum()),'genes p<0.01',int((p<0.01).sum()))
# time-stratified
for tp in ['15 min','30 min','60 min','120 min']:
 aa=[x for x in a if meta.loc[x,'time point']==tp]; nn=[x for x in n if meta.loc[x,'time point']==tp]
 print('time',tp,'n',len(aa),len(nn),'allergic mean',round(D.loc[aa,key_ens].mean(),3),'nonallergic mean',round(D.loc[nn,key_ens].mean(),3))

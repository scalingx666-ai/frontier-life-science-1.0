import pandas as pd,numpy as np,statsmodels.api as sm
from scipy import stats
demo=pd.read_sas('/app/data/raw/DEMO_J.XPT',format='xport')
bio=pd.read_sas('/app/data/raw/BIOPRO_J.XPT',format='xport')
mcq=pd.read_sas('/app/data/raw/MCQ_J.XPT',format='xport')
d=demo[['SEQN','RIDAGEYR','RIAGENDR','WTMEC2YR','SDMVPSU','SDMVSTRA']].merge(bio[['SEQN','LBXSUA']],on='SEQN').merge(mcq[['SEQN','MCQ160N']],on='SEQN')
d=d[(d.RIDAGEYR>=20)&(d.WTMEC2YR>0)&d.LBXSUA.notna()&d.MCQ160N.isin([1,2])].copy()
d['gout']=(d.MCQ160N==1).astype(int); d['age']=d.RIDAGEYR; d['female']=(d.RIAGENDR==2).astype(int)
print('n',len(d),'sum weights',d.WTMEC2YR.sum(),'urate mean',np.average(d.LBXSUA,weights=d.WTMEC2YR),'weighted gout prev',np.average(d.gout,weights=d.WTMEC2YR))
bins=[0,5,6,7,8,20]; labels=['<5','5-<6','6-<7','7-<8','>=8']; d['bin']=pd.cut(d.LBXSUA,bins=bins,labels=labels,right=False)
rows=[]
for lab,g in d.groupby('bin',observed=True):
 w=g.WTMEC2YR; p=np.average(g.gout,weights=w); n=len(g); eff=(w.sum()**2/(w**2).sum()); se=np.sqrt(p*(1-p)/eff)
 rows.append(dict(bin=lab,n=n,weighted_N=w.sum(),effective_n=eff,gout_cases=int(g.gout.sum()),weighted_prev=p,se=se,ci_low=p-1.96*se,ci_high=p+1.96*se,mean_urate=np.average(g.LBXSUA,weights=w)))
x=pd.DataFrame(rows); print('\nBINS\n',x.to_string(index=False))
x.to_csv('/app/analysis/tables/nhanes_urate_bins.tsv',sep='\t',index=False)
# Weighted logistic (frequency weights; design variables not used in point estimates)
X=sm.add_constant(d[['LBXSUA','age','female']]); m=sm.GLM(d.gout,X,family=sm.families.Binomial(),freq_weights=d.WTMEC2YR/np.mean(d.WTMEC2YR)).fit(cov_type='HC0')
print('\nLOGIT per 1 mg/dL')
print(m.summary().tables[1])
print('OR per mg/dL',np.exp(m.params.LBXSUA),'CI',np.exp(m.conf_int().loc['LBXSUA']).tolist(),'p',m.pvalues.LBXSUA)
# threshold contrast: weighted prevalence <6 vs >=6
for t in [6,6.8,7]:
 a=d[d.LBXSUA<t]; b=d[d.LBXSUA>=t]; pa=np.average(a.gout,weights=a.WTMEC2YR); pb=np.average(b.gout,weights=b.WTMEC2YR)
 ea=a.WTMEC2YR.sum()**2/(a.WTMEC2YR**2).sum(); eb=b.WTMEC2YR.sum()**2/(b.WTMEC2YR**2).sum()
 se=np.sqrt(pa*(1-pa)/ea+pb*(1-pb)/eb); print('threshold',t,'prev<',pa,'prev>=',pb,'diff',pb-pa,'se',se,'z',(pb-pa)/se,'p',2*stats.norm.sf(abs((pb-pa)/se)))

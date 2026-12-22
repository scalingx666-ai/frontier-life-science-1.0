import pandas as pd,numpy as np
from scipy import stats
from scipy.optimize import minimize
M=pd.read_csv('analysis/GSE197289_human_HRH1_celltable.tsv.gz',sep='\t')
N=M[M['class']=='neuron'].copy()
print('neurons',len(N),'library medians by subtype',N.groupby('subtype').lib.median().round(0).to_dict())
print('HRH1+ detection by subtype',N.groupby('subtype').HRH1.apply(lambda v:(v>0).mean()).round(3).to_dict())
pick=N.subtype.isin(['SST','NP'])
a=int((N.loc[pick,'HRH1']>0).sum()); b=pick.sum()-a
c=int((N.loc[~pick,'HRH1']>0).sum()); d=(~pick).sum()-c
print('SST/NP vs others Fisher',[[a,b],[c,d]],'OR',stats.fisher_exact([[a,b],[c,d]])[0],'p',stats.fisher_exact([[a,b],[c,d]])[1])
print('SST/NP vs others CP10k Mann-Whitney p',stats.mannwhitneyu(N.loc[pick,'HRH1_CP10k'],N.loc[~pick,'HRH1_CP10k'],alternative='greater').pvalue)
# logistic with pick and library depth, plus donor fixed effects
ll=np.log1p(N.lib); ll=(ll-ll.mean())/ll.std()
D=pd.get_dummies(N.donor,drop_first=True).astype(float).to_numpy()
X=np.column_stack([np.ones(len(N)),pick.astype(float),ll,D]); y=(N.HRH1>0).astype(float).to_numpy()
def nll(b):
 z=X@b; return np.sum(np.logaddexp(0,z)-y*z)
res=minimize(nll,np.zeros(X.shape[1]),jac=lambda b:X.T@(1/(1+np.exp(-X@b))-y),method='BFGS')
beta=res.x; pr=1/(1+np.exp(-X@beta)); cov=np.linalg.inv(X.T@(X*(pr*(1-pr))[:,None])); se=np.sqrt(np.diag(cov)); pv=2*stats.norm.sf(np.abs(beta/se))
print('logistic within neurons: SST/NP beta',round(beta[1],3),'SE',round(se[1],3),'OR',round(np.exp(beta[1]),2),'p',pv[1])
print('logistic within neurons: log_library_z beta',round(beta[2],3),'OR',round(np.exp(beta[2]),2),'p',pv[2])
# rank HRH1 among genes in SST/NP vs other neurons: use full sparse matrix to compute detection rates by subtype
import rdata
o=rdata.parser.parse_file('data/large/GSE197289_human_raw_counts.RDS').object
def pairs(node):
 out=[]
 while node is not None and node.info.type.name=='LIST':
  key=node.tag.value.value.decode(); car,cdr=node.value; out.append((key,car)); node=cdr
 return out
S=dict(pairs(o.attributes)); i=S['i'].value.astype(np.int64); p=S['p'].value.astype(np.int64); x=S['x'].value.astype(np.float64)
genes=np.array([c.value.decode() for c in S['Dimnames'].value[0].value],dtype=object)
barcodes=np.array([c.value.decode() for c in S['Dimnames'].value[1].value],dtype=object)
colmap={b:j for j,b in enumerate(barcodes)}; N['col']=N.V1.map(colmap)
# gene-by-cell nonzero matrix aggregated via detection counts in subtype groups
cols=np.searchsorted(p,np.arange(len(x)),side='right')-1
pickcols=N.loc[pick,'col'].to_numpy(); othercols=N.loc[~pick,'col'].to_numpy()
mask_pick=np.isin(cols,pickcols); mask_other=np.isin(cols,othercols)
rate_pick=np.bincount(i[mask_pick],minlength=len(genes))/len(pickcols)
rate_other=np.bincount(i[mask_other],minlength=len(genes))/len(othercols)
hr=np.flatnonzero(genes=='HRH1')[0]
print('HRH1 detection rate SST/NP',round(rate_pick[hr],3),'other neurons',round(rate_other[hr],3),'difference',round(rate_pick[hr]-rate_other[hr],3))
expressed=(rate_other>=0.01)&(rate_pick>=0.01)
diff=rate_pick-rate_other
print('rank among genes detected >=1% in both groups',int((diff[expressed]>diff[hr]).sum()),'of',int(expressed.sum()),'percentile',round(100*(1-(diff[expressed]>diff[hr]).mean()),2))
print('top 15 genes by detection-rate difference')
for k in np.argsort(-np.where(expressed,diff,-np.inf))[:15]: print(genes[k],round(rate_pick[k],3),round(rate_other[k],3),round(diff[k],3))

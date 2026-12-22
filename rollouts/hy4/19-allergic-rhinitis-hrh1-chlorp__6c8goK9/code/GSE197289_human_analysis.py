import rdata, numpy as np, pandas as pd, time
from scipy import stats
from scipy.optimize import minimize
p='data/large/GSE197289_human_raw_counts.RDS'
t=time.time(); o=rdata.parser.parse_file(p).object; print('RDS parse sec',round(time.time()-t,1),flush=True)

def pairs(node):
 out=[]
 while node is not None and node.info.type.name=='LIST':
  key=node.tag.value.value.decode()
  car,cdr=node.value
  out.append((key,car)); node=cdr
 return out
slots=dict(pairs(o.attributes))
print('slots',[(k,v.info.type.name) for k,v in slots.items()])
i=slots['i'].value.astype(np.int64)
pcol=slots['p'].value.astype(np.int64)
x=slots['x'].value.astype(np.float64)
dims=slots['Dim'].value
dn=slots['Dimnames'].value
genes=np.array([c.value.decode() for c in dn[0].value],dtype=object)
barcodes=np.array([c.value.decode() for c in dn[1].value],dtype=object)
print('dimensions',dims,'genes',len(genes),'cells',len(barcodes),'nnz',len(x),'i range',i.min(),i.max(),'x range',x.min(),x.max())
print('class',slots['class'].value[0].value)
lib=np.zeros(dims[1]); np.add.at(lib,np.searchsorted(pcol,np.arange(len(x)),side='right')-1,x)
print('library sum med/min/max',round(np.median(lib),1),lib.min(),lib.max())
meta=pd.read_csv('data/GSE197289_human_meta.csv.gz')
print('meta shape',meta.shape,'columns',meta.columns.tolist())
print('class counts',meta['class'].value_counts().to_dict())
print('barcode match',meta.V1.isin(barcodes).sum(),'of',len(meta),'duplicates',meta.V1.duplicated().sum())
# map barcodes to matrix columns
colmap={b:j for j,b in enumerate(barcodes)}
meta['col']=meta.V1.map(colmap)
print('mapped cells',meta.col.notna().sum())
# extract selected genes from CSC arrays
wanted=['HRH1','HRH2','HRH3','HRH4','HDC','HNMT','SNAP25','PRPH','TUBB3','CALCA','TRPV1','SCN10A','PIEZO2','PECAM1','CDH5','CPA3','FCER1A','PTPRC','GFAP','MPZ','MBP']
gidx={g:np.flatnonzero(genes==g)[0] for g in wanted if np.any(genes==g)}
print('genes found',len(gidx),'missing',[g for g in wanted if g not in gidx])
target=np.array([gidx[g] for g in gidx],dtype=np.int64)
mask=np.isin(i,target)
pos=np.flatnonzero(mask); ii=i[pos]; cols=np.searchsorted(pcol,pos,side='right')-1; vv=x[pos]
E=pd.DataFrame(index=pd.Index(range(len(barcodes)),name='col'))
for g,k in gidx.items():
 arr=np.zeros(len(barcodes)); sel=ii==k; arr[cols[sel]]=vv[sel]; E[g]=arr
M=meta.merge(E,left_on='col',right_index=True,how='left')
M['lib']=M.col.map(lambda c:lib[c])
M['HRH1_CP10k']=1e4*M.HRH1/M.lib
M.to_csv('analysis/GSE197289_human_HRH1_celltable.tsv.gz',sep='\t',index=False,compression='gzip')
print('\ngene detection summary')
print(E.gt(0).sum().to_string())
# HRH1 detection by class, normalized expression
print('\nHRH1 by class')
for cls,g in M.groupby('class'):
 print(cls,len(g),'HRH1+',int((g.HRH1>0).sum()),'pct',round(100*(g.HRH1>0).mean(),1),'mean CP10k',round(g.HRH1_CP10k.mean(),3),'median lib',g.lib.median())
neurons=M[M['class']=='neuron']; non=M[M['class']!='neuron']
a=int((neurons.HRH1>0).sum()); b=len(neurons)-a; c=int((non.HRH1>0).sum()); d=len(non)-c
print('neuron vs non-neuron Fisher',a,b,c,d,'OR',stats.fisher_exact([[a,b],[c,d]])[0],'p',stats.fisher_exact([[a,b],[c,d]])[1])
print('neuron vs non-neuron CP10k Mann-Whitney p',stats.mannwhitneyu(neurons.HRH1_CP10k,non.HRH1_CP10k,alternative='greater').pvalue)
# logistic detection ~ neuron + log library size
sub=M.dropna(subset=['HRH1','lib'])
loglib=np.log1p(sub.lib); X=np.column_stack([np.ones(len(sub)),(sub['class']=='neuron').astype(float),(loglib-loglib.mean())/loglib.std()])
y=(sub.HRH1>0).astype(float).to_numpy()
def nll(b):
 z=X@b; return np.sum(np.logaddexp(0,z)-y*z)
res=minimize(nll,np.zeros(X.shape[1]),jac=lambda b:X.T@(1/(1+np.exp(-X@b))-y),method='BFGS')
beta=res.x; pr=1/(1+np.exp(-X@beta)); hess=X.T@(X*(pr*(1-pr))[:,None]); cov=np.linalg.inv(hess); se=np.sqrt(np.diag(cov)); zz=beta/se; pv=2*stats.norm.sf(np.abs(zz))
print('\nlogistic HRH1 detection (own MLE):')
for name,b,s_,p_ in zip(['intercept','neuron','log_library_z'],beta,se,pv): print(name,'beta',round(b,4),'SE',round(s_,4),'OR',round(np.exp(b),3),'p',p_)
print('\nHRH1 by neuronal subtype (top 15 by n)')
nt=neurons.copy()
for sid,g in nt.groupby('subtype'):
 print(sid,len(g),'HRH1+',int((g.HRH1>0).sum()),'pct',round(100*(g.HRH1>0).mean(),1),'mean CP10k',round(g.HRH1_CP10k.mean(),3))
# enrichment of HRH1 across neuronal subtypes (chi-square)
tab=pd.crosstab(nt.subtype,nt.HRH1>0)
chi2,pval,dof,exp=stats.chi2_contingency(tab)
print('subtype heterogeneity chi2',round(chi2,2),'dof',dof,'p',pval)
# rank of HRH1 detection among genes; compute nonzero count per gene efficiently
nzgene=np.bincount(i,minlength=len(genes))
rank=(nzgene>nzgene[gidx['HRH1']]).mean()
print('HRH1 detected',nzgene[gidx['HRH1']],'cells; detection percentile among genes',round(100*(1-rank),1))

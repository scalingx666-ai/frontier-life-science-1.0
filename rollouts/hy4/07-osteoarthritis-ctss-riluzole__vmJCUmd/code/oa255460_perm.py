import numpy as np,pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
d='/app/analysis/oa255460'; G=pd.read_csv(d+'/selected_genes.txt',header=None)[0].tolist(); cols=pd.read_csv(d+'/matrix_columns.txt',header=None)[0].tolist()
M=np.load(d+'/selected_counts.npy'); meta=pd.read_csv(d+'/metadata.csv',index_col=0).loc[cols].copy()
tot=meta.nCount_RNA.to_numpy(float); gi={g:i for i,g in enumerate(G)}
x=np.log1p(M[gi['CTSS']]/tot*1e4); cl=meta.celltype.astype(str).to_numpy(); lib=meta.ID.astype(str).to_numpy()
obs=x[cl=='InfC'].mean()-x[cl!='InfC'].mean(); print('InfC n',(cl=='InfC').sum(),'observed mean logCP10K difference',obs)
rng=np.random.default_rng(20261220); nperm=10000; n=len(x); diffs=[]
for batch in range(20):
    rkeys=rng.random((500,n)); fake=np.empty((500,n),dtype='U10')
    for l in np.unique(lib):
        idx=np.flatnonzero(lib==l); ranks=np.argsort(np.argsort(rkeys[:,idx],axis=1),axis=1); fake[:,idx]=cl[idx][ranks]
    iscl=fake=='InfC'; ncl=iscl.sum(1)
    diffs.append((iscl*x).sum(1)/ncl-((~iscl)*x).sum(1)/(n-ncl))
    del rkeys,fake,iscl
diff=np.concatenate(diffs)
p=(np.abs(diff)>=abs(obs)-1e-12).mean(); print('library-stratified permutation p',p,'permutation diff mean/sd',diff.mean(),diff.std(),'min',diff.min(),'max',diff.max())
P=pd.read_csv(d+'/library_pseudobulk.csv')
m=smf.ols('CTSS_logCPM ~ C(Cell_Type) + C(Library)',data=P).fit()
cov=m.get_robustcov_results(cov_type='cluster',groups=P.Library)
coef=[(k,cov.params[i],cov.pvalues[i]) for i,k in enumerate(m.params.index) if 'InfC' in k and 'Cell_Type' in k]
print('pseudobulk library+celltype fixed effect InfC coefficients',[(k,round(v,3),p) for k,v,p in coef])
# InfC OA vs control at library level; exact permutation over 19 labels (3 controls)
I=P[P.Cell_Type=='InfC'].copy(); lab=I.Disease.eq('Control').to_numpy(); stat=I.CTSS_logCPM.to_numpy()
obs2=stat[~lab].mean()-stat[lab].mean()
from itertools import combinations
vals=[]
for c in combinations(range(len(lab)),lab.sum()):
    l=np.ones(len(lab),bool); l[list(c)]=False; vals.append(stat[l].mean()-stat[~l].mean())
print('InfC pseudobulk control vs OA mean logCPM diff',obs2,'exact p',(np.abs(vals)>=abs(obs2)-1e-12).mean(),'n perms',len(vals))
print('OA libraries above max control',(stat[~lab]>stat[lab].max()).sum(),'of',(~lab).sum(),'control values',stat[lab].round(2),'OA range',round(stat[~lab].min(),2),round(stat[~lab].max(),2))

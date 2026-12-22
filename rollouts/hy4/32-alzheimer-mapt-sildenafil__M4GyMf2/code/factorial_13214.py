import pandas as pd, numpy as np, statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests
V=pd.read_pickle('/app/data/GSE13214_values.pkl')
M=pd.read_csv('/app/analysis/tables/GSE13214_samples.csv')
P=pd.read_csv('/app/analysis/tables/GSE13214_platform.csv',dtype=str)
P['ID']=P.ID.astype(int); P=P.set_index('ID')
# flip dye-swap rep2 (test RNA in Cy5)
for s in M[M.rep=='rep2'].gsm: V[s]=-V[s]
M['pair']=M.group+'_'+M.subject.astype(str)+'_'+M.tissue
W=pd.DataFrame({k:V[list(g.gsm)].mean(axis=1) for k,g in M.groupby('pair')})
meta=M.groupby('pair').first()
meta['ADpath']=meta.group.isin(['definitive','pathologic']).astype(int)
meta['dementia']=meta.group.isin(['definitive','other']).astype(int)
meta['sexF']=(meta.gender.astype(str).str.lower()=='female').astype(int)
meta['age']=pd.to_numeric(meta.age,errors='coerce')
meta['braak']=pd.to_numeric(meta.braak,errors='coerce')
meta['cdr']=pd.to_numeric(meta.cdr,errors='coerce')
meta['tissueFC']=(meta.tissue=='frontal_cortex').astype(int)
print('pairs',W.shape,'subjects',meta.groupby('group').first().shape)
print(meta.groupby('group')[['ADpath','dementia','braak','cdr','age']].agg(['mean','count']).to_string())
# subject-level average over tissues
sub=meta.group+'_'+meta.subject.astype(str)
U=pd.DataFrame({k:W[c].mean(axis=1) for k,c in meta.groupby(sub).groups.items() if False})
U=W.T.groupby(sub.values).mean().T
smeta=meta.groupby(sub.values).first()
smeta['age']=smeta.age.astype(float)
print('subject-level',U.shape,smeta.group.value_counts().to_dict())
X=sm.add_constant(smeta[['ADpath','dementia','age','sexF']].astype(float))
# OLS per probe, HC3 robust
Y=U.values.T
B=np.linalg.lstsq(X.values,Y-Y.mean(axis=0,keepdims=True),rcond=None)[0]
def robust_test(j):
    x=X.values; n,p=x.shape
    resid=(Y-Y.mean(axis=0,keepdims=True))-x@B
    inv=np.linalg.inv(x.T@x)
    meat=(x.T@((x*(resid.T**2))@np.ones((p,1))) ) if False else None
    # vectorized HC3-ish (HC1) covariance for coefficient j across genes
    w=resid**2  # p? shape genes x n
    M=(x*(w.T[:,None]*1))  # not used
    cov=np.einsum('ni,nj,gn->ij',x,x,w) if False else None
    return None
# simpler: standard OLS t with BH, plus cluster-free subject-level design
D=len(X)-len(X.columns)
resid=(Y-Y.mean(axis=0,keepdims=True))-X.values@B
sse=(resid**2).sum(axis=0)
se=np.sqrt(sse/D*np.linalg.inv(X.values.T@X.values)[1,1])
t=B[1]/se; p=2*stats.t.sf(abs(t),D); q=multipletests(np.nan_to_num(p,nan=1),method='fdr_bh')[1]
res=pd.DataFrame({'probe':U.index,'symbol':P.loc[U.index,'GenName'].values,'slope_ADpath':B[1],'t':t,'p':p,'q':q})
res.to_csv('/app/analysis/tables/GSE13214_ADpath.csv',index=False)
print('ADpath FDR<0.05',(q<0.05).sum(),'nominal p<0.05',(p<0.05).sum(),'expected',0.05*len(p))
# dementia effect and interaction
X2=sm.add_constant(pd.concat([smeta[['ADpath','dementia','age','sexF']],(smeta.ADpath*smeta.dementia).rename('inter')],axis=1).astype(float))
B2=np.linalg.lstsq(X2.values,Y-Y.mean(axis=0,keepdims=True),rcond=None)[0]
r2=(Y-Y.mean(axis=0,keepdims=True))-X2.values@B2; sse2=(r2**2).sum(0); D2=len(X2)-X2.shape[1]
for j,name in [(2,'dementia'),(5,'inter')]:
    se2=np.sqrt(sse2/D2*np.linalg.inv(X2.values.T@X2.values)[j,j]); t2=B2[j]/se2; p2=2*stats.t.sf(abs(t2),D2); q2=multipletests(np.nan_to_num(p2,nan=1),method='fdr_bh')[1]
    print(name,'FDR<0.05',(q2<0.05).sum(),'nominal',(p2<0.05).sum())
# MAPT probe
pr=2543
print('MAPT ADpath',res[res.probe==pr].to_string(index=False))
mapt=U.loc[pr]
print('MAPT by group',pd.DataFrame({'mapt':mapt,'group':smeta.group}).groupby('group').mapt.agg(['mean','std','count']).to_dict('index'))
print('MAPT anova',stats.f_oneway(*[mapt[smeta.group==g] for g in smeta.group.unique()]))
print('MAPT OLS',sm.OLS(mapt.astype(float),X).fit().summary().tables[1])
# Braak-signature score (top nominal trend genes from independent GSE131617)
tr=pd.read_csv('/app/analysis/tables/GSE131617_braak_trend.csv')
top=tr.nsmallest(200,'p')
topsym={r.symbol:np.sign(r.slope) for r in top.itertuples() if isinstance(r.symbol,str) and r.symbol}
sym2probe={s:[] for s in topsym}
for pid,s in P.GenName.items():
    if s in topsym: sym2probe[s].append(pid)
sel=[(pid,topsym[s]) for s,pids in sym2probe.items() for pid in pids]
print('signature probes mapped',len(sel),'symbols',len({s for s,p in sym2probe.items() if p}))
Z=U.loc[[p for p,_ in sel]]
Zs=((Z-Z.mean(axis=1).values.reshape(-1,1))/Z.std(axis=1).values.reshape(-1,1)).T.dot(np.array([sg for _,sg in sel]))
score=Zs/len(sel)
fit=sm.OLS(score.astype(float),X).fit()
print('signature score OLS coefs',fit.params.to_dict(),'p',fit.pvalues.to_dict())
print('score by group',pd.DataFrame({'score':score,'group':smeta.group}).groupby('group').score.agg(['mean','std']).to_dict('index'))

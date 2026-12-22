"""In vivo IL4Ra blockade with dupilumab (GSE59294): perturbation with controls."""
import sqlite3, os, numpy as np, pandas as pd
from scipy.stats import ttest_rel, ttest_ind, ttest_1samp, spearmanr
RAW='/app/data/raw/'
D=RAW+'GSE59294_sample_tables/'
sdrf=pd.read_csv(RAW+'E-GEOD-59294.sdrf.txt',sep='\t',low_memory=False)
meta=pd.DataFrame({'gsm':sdrf['Assay Name'],'compound':sdrf['FactorValue [compound]'],
                   'time':sdrf['Characteristics[sampling time point]'],
                   'lesion':sdrf['Characteristics [phenotype]'],'individual':sdrf['Characteristics [individual]'],
                   'file':sdrf['Derived Array Data File'],'dose':sdrf['Factor Value [dose]']})
print(meta.groupby(['compound','time','lesion']).size())
E=None
for r in meta.itertuples():
    d=pd.read_csv(D+r.file,sep='\t').set_index('ID_REF')['VALUE']
    E=d if E is None else pd.concat([E,d],axis=1)
E.columns=meta.gsm.values
print('expression',E.shape,'missing',int(E.isna().sum().sum()))
c1=sqlite3.connect(RAW+'hgu133plus2.db/inst/extdata/hgu133plus2.sqlite')
c2=sqlite3.connect(RAW+'org.Hs.eg.db/inst/extdata/org.Hs.eg.sqlite')
e2s=dict((str(g),sym) for g,sym in c2.execute('select g.gene_id,gi.symbol from genes g join gene_info gi on g._id=gi._id'))
p2e=dict((str(a),str(b)) for a,b in c1.execute('select probe_id,gene_id from probes'))
E['symbol']=[e2s.get(p2e.get(p),None) for p in E.index]
print('annotated probes',E.symbol.notna().sum())
# independent IL-13 response signature from GSE37693
g=pd.read_csv('/app/analysis/tables/GSE37693_IL13_vs_control.tsv',sep='\t')
sig=g[(g.q<0.05)&(g.lfc>1)&(g.symbol.notna())].nlargest(100,'t')
sig_genes=sorted(set(sig.symbol))
print('IL13 signature genes',len(sig_genes),sig_genes[:25])
probes=E[E.symbol.isin(sig_genes)].index
Z=E.loc[probes,meta.gsm.values].apply(lambda x:(x-x.mean())/x.std(),axis=1)
score=Z.mean(0)
meta['score']=score.reindex(meta.gsm).values
# negative-control: housekeeping score + random gene sets
hk=['ACTB','GAPDH','RPL13A','TUBB','RPLP0','B2M','HPRT1']
hkp=E[E.symbol.isin(hk)].index
meta['hk_score']=E.loc[hkp,meta.gsm.values].mean(0).reindex(meta.gsm).values
rng=np.random.default_rng(0)
allp=E[E.symbol.notna()].index
randoms=[]
for i in range(500):
    p=rng.choice(allp,size=len(probes),replace=False)
    randoms.append(E.loc[p,meta.gsm.values].mean(0))
R=pd.concat(randoms,axis=1)
def paired_delta(df,label):
    a=df[(df.time=='pre-treatment')&(df.lesion=='skin lesion')]
    b=df[(df.compound=='dupilumab')&(df.lesion=='skin lesion')]
    m=a.merge(b,on='individual',suffixes=('_pre','_post'))
    delta=m.score_post-m.score_pre
    print(label,'paired lesional pre->dupilumab n=',len(m),'mean delta score',round(delta.mean(),3),
          'paired t p',ttest_rel(m.score_post,m.score_pre).pvalue,'sign-consistent',int((delta<0).sum()),'/',len(delta))
    return m
m=paired_delta(meta,'dupilumab group')
if len(m):
    print(m[['individual','gsm_pre','gsm_post','score_pre','score_post','dose_post']].to_string(index=False))
# placebo
a=meta[(meta.time=='pre-treatment')&(meta.lesion=='skin lesion')]
b=meta[(meta.compound=='placebo')&(meta.lesion=='skin lesion')]
mp=a.merge(b,on='individual',suffixes=('_pre','_post'))
print('placebo pairs',len(mp)); print(mp[['individual','score_pre','score_post']].to_string(index=False))
# baseline lesional vs non-lesional (positive control for signature)
pre=meta[meta.time=='pre-treatment']
print('\nbaseline lesional vs nonlesional: mean score',round(pre[pre.lesion=='skin lesion'].score.mean(),3),
      round(pre[pre.lesion=='normal'].score.mean(),3),'Welch p',ttest_ind(pre[pre.lesion=='skin lesion'].score,pre[pre.lesion=='normal'].score,equal_var=False).pvalue)
# housekeeping control on same pairs
if len(m):
    d=m.hk_score_post-m.hk_score_pre
    print('housekeeping score paired delta',round(d.mean(),3),'p',ttest_rel(m.hk_score_post,m.hk_score_pre).pvalue)
# random-set permutation for paired mean delta
if len(m):
    pre_g=m.gsm_pre.values; post_g=m.gsm_post.values
    deltas=(R.loc[post_g].values-R.loc[pre_g].values).mean(0)
    obs=(m.score_post-m.score_pre).mean()
    print('random gene-set paired deltas: mean',round(deltas.mean(),3),'sd',round(deltas.std(),3),
          'empirical p (one-sided, obs below random)',round(float((deltas<=obs).mean()),4),'obs',round(obs,3))
# selected genes: dupilumab-induced changes, paired lesional
if len(m):
    genes=['IL4R','IL13RA1','STAT6','SOCS1','CCL26','POSTN','ALOX15','NOS2','SERPINB4','CLCA1','CCL17','CCL22','IL33','ACTB','GAPDH']
    rows=[]
    for sym in genes:
        pr=E[E.symbol==sym].index
        if len(pr)==0: continue
        v=E.loc[pr,meta.gsm.values].mean(0)
        d=(v.reindex(m.gsm_post).values-v.reindex(m.gsm_pre).values)
        rows.append(dict(gene=sym,n_probes=len(pr),mean_delta=float(np.mean(d)),
                         p=ttest_1samp(d,0).pvalue,frac_down=float((d<0).mean())))
    r=pd.DataFrame(rows); print('\n=== paired lesional gene-level changes (post - pre, dupilumab) ===');
    print(r.to_string(index=False,float_format=lambda x:f'{x:.4g}'))
    r.to_csv('/app/analysis/tables/GSE59294_paired_gene_changes.tsv',sep='\t',index=False)
meta.to_csv('/app/analysis/tables/GSE59294_sample_scores.tsv',sep='\t',index=False)
# Pre-specified core Th2/IL-4/IL-13-inducible genes (from GSE37693 induction, present in skin)
core=['CCL26','SERPINB4','ALOX15','POSTN','SOCS1','CISH']
cp=E[E.symbol.isin(core)].index
print('\ncore genes with probes',sorted(set(E.loc[cp,'symbol'])),'n probes',len(cp))
meta['core_score']=E.loc[cp,meta.gsm.values].apply(lambda x:(x-x.mean())/x.std(),axis=1).mean(0).reindex(meta.gsm).values
if len(m):
    a=(m.core_score_post if False else meta.set_index('gsm').loc[m.gsm_post,'core_score'].values)
    b=meta.set_index('gsm').loc[m.gsm_pre,'core_score'].values
    print('core score paired delta',round(float(np.mean(a-b)),3),'paired t p',ttest_rel(a,b).pvalue,
          'down in',int((a<b).sum()),'/',len(m))
    rand_core=[]
    for i in range(500):
        p=rng.choice(allp,size=len(cp),replace=False)
        v=E.loc[p,meta.gsm.values].apply(lambda x:(x-x.mean())/x.std(),axis=1).mean(0)
        rand_core.append(v.reindex(m.gsm_post).values-v.reindex(m.gsm_pre).values)
    dr=np.array(rand_core).mean(1)
    print('random-set core deltas mean',round(float(dr.mean()),3),'sd',round(float(dr.std()),3),
          'empirical one-sided p',round(float((dr<=np.mean(a-b)).mean()),4))
meta.to_csv('/app/analysis/tables/GSE59294_sample_scores.tsv',sep='\t',index=False)

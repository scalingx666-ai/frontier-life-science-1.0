"""PRISM: tissue-adjusted genotype selectivity and cross-assay controls."""
import csv, json
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm
D='/app/data/'
ph=pd.read_csv(D+'REP_PrimaryDataMatrix.csv',nrows=0)
P=pd.read_csv(D+'REP_PrimaryDataMatrix.csv',index_col=0,dtype={c:np.float32 for c in ph.columns[1:]})
C=pd.read_csv(D+'REP_CompoundList.csv');names=dict(zip(C.IDs,C['Drug.Name']))
M=pd.read_csv(D+'Model.csv').set_index('ModelID')
h=pd.read_csv(D+'CRISPRGeneEffect.csv',nrows=0)
E=pd.read_csv(D+'CRISPRGeneEffect.csv',index_col=0,dtype={c:np.float32 for c in h.columns[1:]})
v600e,braf_other=set(),set()
with open(D+'OmicsSomaticMutations.csv') as f:
    r=csv.reader(f);hd=next(r);ix={k:hd.index(k) for k in ['HugoSymbol','ProteinChange','ModelID']}
    for row in r:
        if row[ix['HugoSymbol']]=='BRAF': (v600e if row[ix['ProteinChange']]=='p.V600E' else braf_other).add(row[ix['ModelID']])
lines=set(P.columns)
grp=pd.Series('WT',index=P.columns)
grp[grp.index.isin(v600e)]='V600E'
grp[grp.index.isin(braf_other)&(grp=='WT')]='BRAF_other'
lin=M.OncotreeLineage.reindex(P.columns).fillna('Unknown')
dummies=pd.get_dummies(lin,prefix='lin',drop_first=True).astype(float)
X=sm.add_constant(pd.concat([pd.get_dummies(grp,drop_first=True).astype(float).drop(columns=['WT'],errors='ignore'),dummies],axis=1))
X=X.loc[:,[c for c in X.columns if c!='BRAF_other']] if 'BRAF_other' in X else X
print('design',X.shape,'V600E lines',int((grp=='V600E').sum()),'WT',int((grp=='WT').sum()),'other BRAF',int((grp=='BRAF_other').sum()))
vem=P.loc['BRD:BRD-K56343971-001-10-6']
# OLS with lineage fixed effects on all lines
y=vem.copy();ok=y.notna();y=y[ok];XX=X.loc[ok].astype(float)
m=sm.OLS(y.astype(float),XX).fit()
print('\nOLS vemurafenib LFC ~ V600E + lineage fixed effects: n',int(m.nobs),'R2',round(m.rsquared,3))
print(' V600E coefficient',round(m.params['V600E'],3),'SE',round(m.bse['V600E'],3),'p',f"{m.pvalues['V600E']:.3g}",
      '95% CI',np.round(m.conf_int().loc['V600E'].values,3))
# null: same coefficient for 1000 random compounds, keeping lineage effects
rng=np.random.default_rng(3);ids=list(P.index)
co=[];pv=[]
for cid in ids:
    yy=P.loc[cid];ok2=yy.notna(); yy=yy[ok2].astype(float);XX2=X.loc[ok2].astype(float)
    if ok2.sum()<200: continue
    mm=sm.OLS(yy,XX2).fit();co.append(mm.params.get('V600E',np.nan));pv.append(mm.pvalues.get('V600E',np.nan))
co=np.array(co);pv=np.array(pv)
print('NULL distribution of V600E coefficient over',len(co),'compounds: median',round(np.nanmedian(co),3),
      '5% quantile',round(np.nanpercentile(co,5),3),'min',round(np.nanmin(co),3))
print('vemurafenib coefficient percentile',round(float((co<=m.params['V600E']).mean()),5),
      'rank',int((co<m.params['V600E']).sum())+1,'of',len(co))
# ROC AUC for melanoma V600E vs BRAF WT
mel=M.OncotreePrimaryDisease.reindex(P.columns).eq('Melanoma')
A=sorted(set(P.columns[mel])&v600e);B=sorted(set(P.columns[mel])-v600e-braf_other)
lab=np.r_[np.ones(len(A)),np.zeros(len(B))];val=vem.reindex(A+B).to_numpy(float)
ok=np.isfinite(val);lab,val=lab[ok],val[ok]
from sklearn.metrics import roc_auc_score
auc=roc_auc_score(lab,-val)
# bootstrap CI
rng=np.random.default_rng(7);bs=[]
for _ in range(2000):
    i=rng.integers(0,len(val),len(val))
    if len(set(lab[i]))<2: continue
    bs.append(roc_auc_score(lab[i],-val[i]))
print('\nROC AUC (vemurafenib LFC classifying V600E among melanoma)',round(auc,3),
      'bootstrap 95% CI',np.round(np.percentile(bs,[2.5,97.5]),3),'n',len(val))
# cross-assay: two RAF inhibitors and one MEK inhibitor in V600E melanoma
for drug in ['VEMURAFENIB','PLX4720','PLX8394','DABRAFENIB','TRAMETINIB','SELUMETINIB']:
    cid=C[C['Drug.Name']==drug].IDs
    if len(cid)==0: continue
    v=P.loc[cid.iloc[0]]
    a,b=v.reindex(A).dropna(),v.reindex(B).dropna()
    if len(a)>2 and len(b)>2:
        print(' DRUG',drug,'median LFC V600E',round(a.median(),3),'WT',round(b.median(),3),
              'MW p',f'{stats.mannwhitneyu(a,b)[1]:.3g}')
# compare median differences of all compounds (robust to outliers)
meddiff=np.nanmedian(P[A].to_numpy(float),axis=1)-np.nanmedian(np.nan_to_num(P[B].to_numpy(float),nan=np.nan),axis=1)
idx=list(P.index).index('BRD:BRD-K56343971-001-10-6')
print('\nMedian-difference percentile of vemurafenib among compounds',
      round(float((meddiff<meddiff[idx]).mean()),5),'rank',int((meddiff<meddiff[idx]).sum())+1,'of',len(meddiff))
json.dump({'ols':{'n':int(m.nobs),'coef':float(m.params['V600E']),'p':float(m.pvalues['V600E']),
  'ci':[float(x) for x in m.conf_int().loc['V600E'].values],'r2':float(m.rsquared),
  'null_median':float(np.nanmedian(co)),'null_min':float(np.nanmin(co)),
  'percentile':float((co<=m.params['V600E']).mean()),'rank':int((co<m.params['V600E']).sum())+1,'n_compounds':len(co)},
 'auc':{'value':float(auc),'ci':[float(x) for x in np.percentile(bs,[2.5,97.5])],'n':int(len(val))},
 'median_diff_percentile':float((meddiff<meddiff[idx]).mean())},
 open('/app/analysis/tables/prism_controls.json','w'),indent=1)

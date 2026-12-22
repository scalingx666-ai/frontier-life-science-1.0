"""E-GEOD-42872: A375 (BRAF V600E) 10 uM vemurafenib vs vehicle, 24 h, 3+3 arrays.

Own re-analysis of ArrayExpress processed log2 intensities (probe level), with
Bioconductor hugene10sttranscriptcluster.db + org.Hs.eg.db annotation.
"""
import sqlite3, json
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
D='/app/data/'
veh=['GSM1052615','GSM1052616','GSM1052617']
drug=['GSM1052618','GSM1052619','GSM1052620']
X=pd.concat([pd.read_csv(f'{D}geod42872_{g}.txt',sep='\t').set_index('ID_REF').VALUE.rename(g) for g in veh+drug],axis=1)
X.index=X.index.astype(str)
print('expression matrix',X.shape,'NaNs',int(X.isna().sum().sum()))
print('sample medians/means (normalization control):')
for c in X: print(' ',c,round(X[c].median(),3),round(X[c].mean(),3))
# annotation
c1=sqlite3.connect(D+'hugene10sttranscriptcluster.db/inst/extdata/hugene10sttranscriptcluster.sqlite')
c2=sqlite3.connect(D+'org.Hs.eg.db/inst/extdata/org.Hs.eg.sqlite')
pr=pd.DataFrame(c1.execute('select probe_id,gene_id from probes').fetchall(),columns=['probe','entrez'])
gi=pd.DataFrame(c2.execute('select _id,symbol from gene_info').fetchall(),columns=['entrez','symbol'])
pr['entrez']=pd.to_numeric(pr.entrez,errors='coerce')
gi['entrez']=pd.to_numeric(gi.entrez,errors='coerce')
ann=pr.merge(gi,on='entrez',how='left').dropna(subset=['entrez']).drop_duplicates('probe').set_index('probe')
X['symbol']=ann.symbol.reindex(X.index).values
print('probes with gene symbol',int(X.symbol.notna().sum()),'unique symbols',X.symbol.nunique())

a=X[veh].to_numpy(float);b=X[drug].to_numpy(float)
t,p=stats.ttest_ind(b,a,axis=1,equal_var=False)
fc=b.mean(1)-a.mean(1)
ok=np.isfinite(p)
q=np.full_like(p,np.nan);q[ok]=multipletests(p[ok],method='fdr_bh')[1]
R=pd.DataFrame({'probe':X.index,'symbol':X.symbol.values,'log2FC_drug_minus_vehicle':fc,'t':t,'p':p,'q':q,
   'mean_vehicle':a.mean(1),'mean_drug':b.mean(1)})
R=R.sort_values('t')
print('\nGENOME-WIDE differential expression: n tested',int(ok.sum()),'n q<0.05',int((R.q<0.05).sum()),
      'n |log2FC|>1 & q<0.05',int(((R.q<0.05)&(R['log2FC_drug_minus_vehicle'].abs()>1)).sum()))
print('top 15 DOWN-regulated probes by t:')
print(R.head(15)[['symbol','log2FC_drug_minus_vehicle','t','p','q']].to_string(index=False,float_format=lambda x:f'{x:.3g}'))
erk=['DUSP6','SPRY2','SPRY4','DUSP4','DUSP5','ETV1','ETV4','ETV5','ERRFI1']
print('\nERK-OUTPUT genes (rank by t of most significant probe per gene):')
for g in erk+['GAPDH','ACTB','TUBB','MITF','BRAF','CCND1','MYC','FOS','EGR1']:
    s=R[R.symbol==g].sort_values('t')
    if len(s):
        top=s.iloc[0];rank=int(R.reset_index(drop=True).index[R.probe==top.probe][0])+1
        print(' ',g,'n probes',len(s),'best log2FC',round(top.log2FC_drug_minus_vehicle,3),
              'p',f'{top.p:.3g}','q',f'{top.q:.3g}','genome-wide t-rank',rank,'of',len(R))
# signature score: mean of z-scored (across 6 arrays) log2 intensity for ERK genes
Z=X[veh+drug].apply(lambda r:(r-r.mean())/r.std(),axis=1)
sig=Z.loc[X.symbol.isin(erk).values].mean(axis=0)
print('\nERK-output signature (mean probe z per sample):')
for g in veh+drug: print(' ',g,round(sig[g],3))
u,pu=stats.mannwhitneyu(sig[veh],sig[drug])
print('vehicle mean',round(sig[veh].mean(),3),'drug mean',round(sig[drug].mean(),3),
      'difference',round(sig[drug].mean()-sig[veh].mean(),3),'MW p (small n)',f'{pu:.3g}')
# gene-set control: random 9-symbol sets from expressed background
back=X.symbol.dropna().unique()
rng=np.random.default_rng(11);ds=[];allz=Z.copy();allz['symbol']=X.symbol.values
for _ in range(10000):
    gs=rng.choice(back,len(erk),replace=False)
    s=allz[allz.symbol.isin(gs)].drop(columns='symbol').mean(axis=0)
    ds.append(s[drug].mean()-s[veh].mean())
ds=np.array(ds);obs=sig[drug].mean()-sig[veh].mean()
print('GENE-SET CONTROL: observed signature change',round(obs,3),'null mean',round(ds.mean(),3),
      'sd',round(ds.std(),3),'empirical p',round(float((ds<=obs).mean()),5),
      'rank',int((ds<=obs).sum()+1),'of',len(ds))
# housekeeping control
house=['GAPDH','ACTB','TUBB','PPIA','RPL13A','B2M','HPRT1','GUSB','PGK1','ENO1','LDHA','SDHA']
hs=Z.loc[X.symbol.isin(house).values].mean(axis=0)
print('HOUSEKEEPING signature change (drug-vehicle)',round(hs[drug].mean()-hs[veh].mean(),3))
R.to_csv('/app/analysis/tables/geo42872_de.csv',index=False)
json.dump({'n_probes':int(X.shape[0]),'n_q05':int((R.q<0.05).sum()),
 'erk_signature':{'erk_genes':erk,'vehicle':float(sig[veh].mean()),'drug':float(sig[drug].mean()),
  'change':float(obs),'gene_set_p':float((ds<=obs).mean()),'housekeeping_change':float(hs[drug].mean()-hs[veh].mean())},
 'erk_gene_ranks':{g:{'log2fc':float(R[R.symbol==g].sort_values('t').iloc[0].log2FC_drug_minus_vehicle),
    'q':float(R[R.symbol==g].sort_values('t').iloc[0].q),
    'rank':int(R.reset_index(drop=True).index[R.probe==R[R.symbol==g].sort_values('t').iloc[0].probe][0]+1)}
   for g in erk if len(R[R.symbol==g])}},
 open('/app/analysis/tables/geo_results.json','w'),indent=1)

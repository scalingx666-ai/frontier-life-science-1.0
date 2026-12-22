import pandas as pd,numpy as np,json
from scipy import stats
fn='/app/data/CRISPRGeneEffect_25Q3_subsetted.csv'
d=pd.read_csv(fn,low_memory=False,usecols=None)
X=d.iloc[:,8:].astype('float32'); genes=X.columns.tolist(); n=X.notna().sum()
cr=pd.read_csv('depmap_BUB1_partial_codependency.csv',index_col=0).iloc[:,0]
print('coverage quantiles',n.quantile([0,.01,.05,.1,.25,.5,.75,1]).to_dict())
for cutoff in [1000,1100,1150,1180]:
 ok=n[cr.index]>=cutoff
 print('cutoff',cutoff,'genes',ok.sum(),'SAC available')
 crv=cr[ok&(cr.index!='BUB1')].dropna().sort_values(ascending=False)
 SAC=['BUB1B','BUB3','MAD1L1','MAD2L1','MAD2L2','CDC20','TTK','AURKB','PLK1','SGO1','SGO2','CENPE','CENPF','KNL1','NDC80','MIS12','DSN1','NSL1','ZW10','ZWILCH','KNTC1','TRIP13','PTTG1','CDC27','ANAPC1','ANAPC4','ANAPC5','ANAPC7','CDC16','CDC23']
 SAC=[g for g in SAC if g in crv.index]
 if not SAC: continue
 ranks=crv.rank(ascending=False); rng=np.random.default_rng(42); pool=crv.drop(SAC).values
 null=np.array([rng.choice(pool,len(SAC),replace=False).mean() for _ in range(10000)])
 print('  n',len(crv),'SAC',len(SAC),'SAC mean',crv[SAC].mean(),'all mean',crv.mean(),'MW p',stats.mannwhitneyu(crv[SAC],crv.drop(SAC),alternative='greater').pvalue,
       'perm p',(sum(null>=crv[SAC].mean())+1)/(len(null)+1),'median rank',ranks[SAC].median(),'top100',sum(ranks[SAC]<=100),
       'hypergeom100',stats.hypergeom.sf(sum(ranks[SAC]<=100)-1,len(crv),len(SAC),100))
 if cutoff==1150:
  print('\ntop30 high-coverage correlations');print(crv.head(30).to_string())
  print('\nSAC correlations');print(crv[SAC].sort_values(ascending=False).to_string())
  out={'coverage_cutoff':cutoff,'n_genes':len(crv),'SAC':SAC,'SAC_mean':float(crv[SAC].mean()),'SAC_median':float(crv[SAC].median()),'all_mean':float(crv.mean()),'all_median':float(crv.median()),'MW_p':float(stats.mannwhitneyu(crv[SAC],crv.drop(SAC),alternative='greater').pvalue),'perm_p':float((sum(null>=crv[SAC].mean())+1)/(len(null)+1)),'median_rank':float(ranks[SAC].median()),'top100':int(sum(ranks[SAC]<=100)),'top500':int(sum(ranks[SAC]<=500)),'hypergeom100':float(stats.hypergeom.sf(sum(ranks[SAC]<=100)-1,len(crv),len(SAC),100)),'top30':crv.head(30).to_dict(),'SAC_r':crv[SAC].to_dict()}
  json.dump(out,open('depmap_codependency_filtered.json','w'),indent=2)

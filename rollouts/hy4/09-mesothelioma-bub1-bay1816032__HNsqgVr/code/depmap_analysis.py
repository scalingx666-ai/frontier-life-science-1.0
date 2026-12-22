import pandas as pd, numpy as np, json
from scipy import stats
from statsmodels.stats.multitest import multipletests
from statsmodels.formula.api import ols
fn='/app/data/CRISPRGeneEffect_25Q3_subsetted.csv'
d=pd.read_csv(fn,low_memory=False)
meta=d.columns[:8].tolist(); genes=d.columns[8:].tolist()
X=d[genes].astype('float32')
y=X['BUB1'].values
mpm=(d['lineage_2']=='Pleural Mesothelioma').values
print('shape',d.shape,'genes',len(genes),'MPM',mpm.sum(),'NaNs',int(X.isna().sum().sum()))
print('MPM names',d.loc[mpm,'cell_line_display_name'].tolist())
# basic dependency
print('\nBUB1 MPM mean,median,sd',y[mpm].mean(),np.median(y[mpm]),y[mpm].std(ddof=1))
print('BUB1 other mean,median,sd',y[~mpm].mean(),np.median(y[~mpm]),y[~mpm].std(ddof=1))
print('fraction MPM < -0.5',np.mean(y[mpm]<-0.5),'fraction all < -0.5',np.mean(y<-0.5))
print('Welch',stats.ttest_ind(y[mpm],y[~mpm],equal_var=False))
print('MannWhitney',stats.mannwhitneyu(y[mpm],y[~mpm],alternative='less'))
# common essential baseline from most consistently negative genes, excluding BUB1
means=X.mean(); sds=X.std()
cand=[g for g in genes if g!='BUB1' and means[g]<-0.45]
cand=sorted(cand,key=lambda g:(-means[g],sds[g]))[:100]
baseline=X[cand].mean(axis=1).values
print('n common-essential-like genes',len(cand),'first',cand[:10],'baseline mean',baseline.mean(),'corr baseline/BUB1',stats.pearsonr(baseline,y))
# OLS with baseline covariate
m=d[['BUB1']].copy(); m['MPM']=mpm.astype(int); m['baseline']=baseline
fit=ols('BUB1 ~ MPM + baseline',data=m).fit()
print('\nOLS',fit.params.to_dict(),'p',fit.pvalues.to_dict(),'R2',fit.rsquared)
# all-gene Welch differential (MPM vs other)
A=X.values.astype('float64'); A1=A[mpm]; A0=A[~mpm]
mean1=np.nanmean(A1,axis=0); mean0=np.nanmean(A0,axis=0)
var1=np.nanvar(A1,axis=0,ddof=1); var0=np.nanvar(A0,axis=0,ddof=1)
n1,n0=A1.shape[0],A0.shape[0]
se=np.sqrt(var1/n1+var0/n0); tt=(mean1-mean0)/se
df=(var1/n1+var0/n0)**2/((var1/n1)**2/(n1-1)+(var0/n0)**2/(n0-1))
p=2*stats.t.sf(np.abs(tt),df); q=multipletests(p,method='fdr_bh')[1]
res=pd.DataFrame({'gene':genes,'mean_all':means.values,'mean_MPM':mean1,'mean_other':mean0,'delta':mean1-mean0,'t':tt,'p':p,'q':q}).set_index('gene')
b=res.loc['BUB1']
print('\nBUB1 gene-wise MPM selectivity',b.to_dict())
print('rank by negative delta',int((res.delta<b.delta).sum()+1),'of',len(res),'percentile',float(stats.percentileofscore(-res.delta,-b.delta)))
print('rank by negative t',int((res.t<b.t).sum()+1),'of',len(res))
print('BH q<0.05 genes',int((res.q<0.05).sum()),'BUB1 q',b.q)
ess=res[res.mean_all<-0.45]
print('\nessential-like genes',len(ess),'BUB1 delta rank among them',int((ess.delta<b.delta).sum()+1),'percentile',float(stats.percentileofscore(-ess.delta,-b.delta)))
print('essential median delta',ess.delta.median(),'nonessential median delta',res[res.mean_all.abs()<0.1].delta.median())
print('\ntop 20 MPM-selective genes by t')
print(res.sort_values('t').head(20)[['mean_all','mean_MPM','mean_other','delta','t','q']].to_string())
# lineage means
lm=d.assign(BUB1=y).groupby('lineage_1').BUB1.agg(['count','mean','median']).sort_values('mean')
print('\nlineage means (most negative first)');print(lm.to_string())
# Coessentiality partial correlations against common-essential baseline
def resid(v):
 z=np.column_stack([np.ones(len(v)),baseline]); beta=np.linalg.lstsq(z,v,rcond=None)[0]; return v-z@beta
x=resid(y); XX=np.apply_along_axis(resid,0,A)
xx=XX/np.linalg.norm(XX,axis=0); xn=x/np.linalg.norm(x)
corr=xx.T@xn
cr=pd.Series(corr,index=genes).sort_values(ascending=False)
print('\nTop 25 BUB1 partial co-dependencies');print(cr.head(25).to_string())
SAC=['BUB1B','BUB3','MAD1L1','MAD2L1','MAD2L2','CDC20','TTK','AURKB','PLK1','SGO1','SGO2','CENPE','CENPF','KNL1','NDC80','MIS12','DSN1','NSL1','ZW10','ZWILCH','KNTC1','TRIP13','PTTG1','CDC27','ANAPC1','ANAPC4','ANAPC5','ANAPC7','CDC16','CDC23']
SAC=[g for g in SAC if g in cr.index and g!='BUB1']
print('\nSAC genes present',len(SAC),SAC)
print('SAC partial corr mean/median',cr[SAC].mean(),cr[SAC].median(),'all genes mean/median',cr.mean(),cr.median())
print('SAC vs rest MannWhitney',stats.mannwhitneyu(cr[SAC],cr.drop(SAC),alternative='greater'))
rng=np.random.default_rng(42); pool=cr.drop(SAC).values
null=np.array([rng.choice(pool,len(SAC),replace=False).mean() for _ in range(10000)])
print('permutation p',float((null>=cr[SAC].mean()).mean()+1)/10001,'null 95%',np.quantile(null,.95))
# SAC gene rank / top 100 enrichment
ranks=cr.rank(ascending=False); print('SAC median rank',ranks[SAC].median(),'n in top100',sum(ranks[SAC]<=100),'n in top500',sum(ranks[SAC]<=500))
print('hypergeom top100 p',stats.hypergeom.sf(sum(ranks[SAC]<=100)-1,len(cr),len(SAC),100))
# Save compact results
out={'n_models':len(d),'n_genes':len(genes),'n_MPM':int(mpm.sum()),'MPM_names':d.loc[mpm,'cell_line_display_name'].tolist(),
 'BUB1':{'mean_all':float(means['BUB1']),'median_all':float(np.median(y)),'mean_MPM':float(y[mpm].mean()),'mean_other':float(y[~mpm].mean()),
 'sd_MPM':float(y[mpm].std(ddof=1)),'sd_other':float(y[~mpm].std(ddof=1)),'frac_MPM_below_-0.5':float(np.mean(y[mpm]<-0.5)),'frac_all_below_-0.5':float(np.mean(y<-0.5))},
 'tests':{'welch_t':float(stats.ttest_ind(y[mpm],y[~mpm],equal_var=False).statistic),'welch_p':float(stats.ttest_ind(y[mpm],y[~mpm],equal_var=False).pvalue),
 'MW_U':float(stats.mannwhitneyu(y[mpm],y[~mpm],alternative='less').statistic),'MW_p':float(stats.mannwhitneyu(y[mpm],y[~mpm],alternative='less').pvalue),
 'OLS_MPM_coef':float(fit.params['MPM']),'OLS_MPM_p':float(fit.pvalues['MPM']),'OLS_R2':float(fit.rsquared),
 'BH_q_BUB1':float(b.q),'rank_delta':int((res.delta<b.delta).sum()+1),'rank_t':int((res.t<b.t).sum()+1),'n_BH_significant':int((res.q<0.05).sum()),
 'rank_delta_essential':int((ess.delta<b.delta).sum()+1),'n_essential':len(ess)},
 'top_selectivity':res.sort_values('t').head(20).reset_index().to_dict('records'),
 'lineage_means':lm.reset_index().to_dict('records'),
 'top_codependencies':cr.head(25).reset_index().to_dict('records'),
 'SAC_codependency':{'genes':SAC,'mean':float(cr[SAC].mean()),'median':float(cr[SAC].median()),'all_mean':float(cr.mean()),'all_median':float(cr.median()),
  'MW_p':float(stats.mannwhitneyu(cr[SAC],cr.drop(SAC),alternative='greater').pvalue),'permutation_p':float((null>=cr[SAC].mean()).sum()+1)/10001,
  'median_rank':float(ranks[SAC].median()),'n_top100':int(sum(ranks[SAC]<=100)),'n_top500':int(sum(ranks[SAC]<=500)),
  'hypergeom_top100_p':float(stats.hypergeom.sf(sum(ranks[SAC]<=100)-1,len(cr),len(SAC),100))}}
json.dump(out,open('depmap_results.json','w'),indent=2)
res.to_csv('depmap_gene_selectivity.csv')
cr.to_csv('depmap_BUB1_partial_codependency.csv',header=['partial_r'])

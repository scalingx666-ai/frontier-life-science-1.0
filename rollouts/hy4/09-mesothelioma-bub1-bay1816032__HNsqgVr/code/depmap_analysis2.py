import pandas as pd, numpy as np, json
from scipy import stats
from statsmodels.stats.multitest import multipletests
from statsmodels.formula.api import ols
fn='/app/data/CRISPRGeneEffect_25Q3_subsetted.csv'
d=pd.read_csv(fn,low_memory=False)
genes=d.columns[8:].tolist(); X=d[genes].astype('float32'); A=X.values.astype('float64')
y=X['BUB1'].values; mpm=(d['lineage_2']=='Pleural Mesothelioma').values
print('shape',d.shape,'genes',len(genes),'MPM',mpm.sum(),'NaNs',int(X.isna().sum().sum()))
# common essential baseline
means=X.mean(); sds=X.std()
cand=[g for g in genes if g!='BUB1' and means[g]<-0.45]; cand=sorted(cand,key=lambda g:(-means[g],sds[g]))[:100]
baseline=X[cand].mean(axis=1).values
print('baseline NaNs',np.isnan(baseline).sum(),'corr baseline/BUB1',stats.pearsonr(baseline[~np.isnan(y)],y[~np.isnan(y)]))
# residualization
def resid(v,keep=None):
 z=np.column_stack([np.ones(len(v)),baseline]); ok=~np.isnan(v)&~np.isnan(baseline)
 if keep is not None: ok &= keep
 beta=np.linalg.lstsq(z[ok],v[ok],rcond=None)[0]; return v-z@beta
x=resid(y)
# NaN-aware Welch and partial correlation in one pass
n1,n0=mpm.sum(),(~mpm).sum()
recs=[]; cors=[]
for j,g in enumerate(genes):
 v=A[:,j]; ok=~np.isnan(v)
 a=v[mpm&ok]; b=v[(~mpm)&ok]
 ma,mb=a.mean(),b.mean(); va,vb=a.var(ddof=1),b.var(ddof=1)
 se=np.sqrt(va/len(a)+vb/len(b)); t=(ma-mb)/se if se>0 else np.nan
 df=(va/len(a)+vb/len(b))**2/((va/len(a))**2/(len(a)-1)+(vb/len(b))**2/(len(b)-1))
 p=2*stats.t.sf(abs(t),df) if np.isfinite(t) else np.nan
 # partial correlation: residualize gene on baseline then correlate with BUB1 residual
 vr=resid(v); ok2=~np.isnan(vr)&~np.isnan(x)
 r=np.corrcoef(vr[ok2],x[ok2])[0,1] if ok2.sum()>10 else np.nan
 recs.append((g,means[g],ma,mb,ma-mb,t,p,len(a),len(b))); cors.append(r)
res=pd.DataFrame(recs,columns=['gene','mean_all','mean_MPM','mean_other','delta','t','p','n_MPM','n_other']).set_index('gene')
cr=pd.Series(cors,index=genes)
valid=res.p.notna(); qs=np.full(len(res),np.nan); qs[valid]=multipletests(res.p[valid],method='fdr_bh')[1]; res['q']=qs
b=res.loc['BUB1']
print('\nBUB1 selectivity',b.to_dict())
print('valid genes',valid.sum(),'BUB1 rank delta',int((res.delta[valid]<b.delta).sum()+1),'of',valid.sum(),'percentile',stats.percentileofscore(-res.delta[valid],-b.delta))
print('BUB1 rank t',int((res.t[valid]<b.t).sum()+1),'BH q<0.05',int((res.q<0.05).sum()))
ess=res[valid&(res.mean_all<-0.45)]
print('essential-like',len(ess),'BUB1 rank',int((ess.delta<b.delta).sum()+1),'percentile',stats.percentileofscore(-ess.delta,-b.delta),'median delta',ess.delta.median())
print('\ntop MPM selective');print(res[valid].sort_values('t').head(20)[['mean_all','mean_MPM','mean_other','delta','t','q']].to_string())
# co-dependency
crv=cr.dropna(); crv=crv.sort_values(ascending=False)
SAC=['BUB1B','BUB3','MAD1L1','MAD2L1','MAD2L2','CDC20','TTK','AURKB','PLK1','SGO1','SGO2','CENPE','CENPF','KNL1','NDC80','MIS12','DSN1','NSL1','ZW10','ZWILCH','KNTC1','TRIP13','PTTG1','CDC27','ANAPC1','ANAPC4','ANAPC5','ANAPC7','CDC16','CDC23']
SAC=[g for g in SAC if g in crv.index and g!='BUB1']
print('\nvalid correlations',len(crv)); print('top25',crv.head(25).to_string())
print('SAC n',len(SAC),'mean',crv[SAC].mean(),'median',crv[SAC].median(),'all mean',crv.mean(),'median',crv.median())
print('MW',stats.mannwhitneyu(crv[SAC],crv.drop(SAC),alternative='greater'))
rng=np.random.default_rng(42); pool=crv.drop(SAC).values
null=np.array([rng.choice(pool,len(SAC),replace=False).mean() for _ in range(10000)])
print('perm p',(null>=crv[SAC].mean()).mean(),'null95',np.quantile(null,.95))
ranks=crv.rank(ascending=False)
print('median rank',ranks[SAC].median(),'top100',sum(ranks[SAC]<=100),'top500',sum(ranks[SAC]<=500),'hypergeom100',stats.hypergeom.sf(sum(ranks[SAC]<=100)-1,len(crv),len(SAC),100))
# lineage means
lm=d.assign(BUB1=y).groupby('lineage_1').BUB1.agg(['count','mean','median']).sort_values('mean')
print('\nlineage means');print(lm.to_string())
# OLS
m=d[['BUB1']].copy();m['MPM']=mpm.astype(int);m['baseline']=baseline
fit=ols('BUB1 ~ MPM + baseline',data=m).fit(); print('\nOLS',fit.params.to_dict(),fit.pvalues.to_dict(),fit.rsquared)
# save
out={'n_models':len(d),'n_genes':len(genes),'n_MPM':int(mpm.sum()),'MPM_names':d.loc[mpm,'cell_line_display_name'].tolist(),
'BUB1':{'mean_all':float(means['BUB1']),'median_all':float(np.median(y)),'mean_MPM':float(y[mpm].mean()),'mean_other':float(y[~mpm].mean()),'sd_MPM':float(y[mpm].std(ddof=1)),'sd_other':float(y[~mpm].std(ddof=1)),'frac_MPM_below_-0.5':float(np.mean(y[mpm]<-0.5)),'frac_all_below_-0.5':float(np.mean(y<-0.5))},
'tests':{'welch_t':float(stats.ttest_ind(y[mpm],y[~mpm],equal_var=False).statistic),'welch_p':float(stats.ttest_ind(y[mpm],y[~mpm],equal_var=False).pvalue),'MW_p':float(stats.mannwhitneyu(y[mpm],y[~mpm],alternative='less').pvalue),'OLS_MPM_coef':float(fit.params['MPM']),'OLS_MPM_p':float(fit.pvalues['MPM']),'OLS_R2':float(fit.rsquared),'BH_q_BUB1':float(b.q),'rank_delta':int((res.delta[valid]<b.delta).sum()+1),'rank_t':int((res.t[valid]<b.t).sum()+1),'n_valid':int(valid.sum()),'n_BH_significant':int((res.q<0.05).sum()),'rank_delta_essential':int((ess.delta<b.delta).sum()+1),'n_essential':len(ess)},
'top_selectivity':res[valid].sort_values('t').head(20).reset_index().to_dict('records'),'lineage_means':lm.reset_index().to_dict('records'),
'top_codependencies':crv.head(25).reset_index().to_dict('records'),
'SAC_codependency':{'genes':SAC,'mean':float(crv[SAC].mean()),'median':float(crv[SAC].median()),'all_mean':float(crv.mean()),'all_median':float(crv.median()),'MW_p':float(stats.mannwhitneyu(crv[SAC],crv.drop(SAC),alternative='greater').pvalue),'permutation_p':float(((null>=crv[SAC].mean()).sum()+1)/(len(null)+1)),'median_rank':float(ranks[SAC].median()),'n_top100':int(sum(ranks[SAC]<=100)),'n_top500':int(sum(ranks[SAC]<=500)),'hypergeom_top100_p':float(stats.hypergeom.sf(sum(ranks[SAC]<=100)-1,len(crv),len(SAC),100))}}
json.dump(out,open('depmap_results.json','w'),indent=2)
res.to_csv('depmap_gene_selectivity.csv'); cr.to_csv('depmap_BUB1_partial_codependency.csv',header=['partial_r'])

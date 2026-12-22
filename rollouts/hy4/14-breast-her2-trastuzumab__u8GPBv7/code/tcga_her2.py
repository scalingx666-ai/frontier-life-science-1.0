"""TCGA BRCA: ERBB2 amplification/overexpression defines a tumour subset.
Raw/near-raw matrices from UCSC Xena TCGA hub (GDC-derived).
"""
import gzip, json
import numpy as np, pandas as pd
from scipy import stats
from sklearn.mixture import GaussianMixture
from sklearn.metrics import roc_auc_score

D='/app/data/'; OUT='/app/analysis/outputs/'
res={}

expr=pd.read_csv(D+'xena_HiSeqV2.gz',sep='\t',index_col=0)
cn=pd.read_csv(D+'xena_Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes.gz',sep='\t',index_col=0)
cl=pd.read_csv(D+'BRCA_clinicalMatrix',sep='\t',index_col=0,low_memory=False)
res['shapes']={'expr':list(expr.shape),'cn':list(cn.shape),'clinical':list(cl.shape)}
samples=sorted(set(expr.columns)&set(cn.columns)&set(cl.index))
res['n_matched_samples']=len(samples)
E=expr[samples]; C=cn[samples]; P=cl.loc[samples]

e=E.loc['ERBB2'].astype(float); c=C.loc['ERBB2'].astype(float)
res['ERBB2_expr_range']=[float(e.min()),float(e.max())]
res['GISTIC_counts']={str(k):int(v) for k,v in c.value_counts().sort_index().items()}
amp=(c==2); nonamp=(c<=1)
res['n_amp']=int(amp.sum()); res['n_nonamp']=int(nonamp.sum())
ea,en=e[amp].values,e[nonamp].values
u=stats.mannwhitneyu(ea,en,alternative='greater')
res['amp_vs_nonamp']={'median_amp':float(np.median(ea)),'median_nonamp':float(np.median(en)),
 'mean_amp':float(ea.mean()),'mean_nonamp':float(en.mean()),'delta_log2':float(ea.mean()-en.mean()),
 'fold_change_linear':float(2**(ea.mean()-en.mean())),'U':float(u.statistic),'p':float(u.pvalue),
 'auc':float(u.statistic/(len(ea)*len(en))),
 'cohen_d':float((ea.mean()-en.mean())/np.sqrt(((len(ea)-1)*ea.var(ddof=1)+(len(en)-1)*en.var(ddof=1))/(len(ea)+len(en)-2)))}
res['spearman_cn_expr']={'rho':float(stats.spearmanr(c,e).statistic),'p':float(stats.spearmanr(c,e).pvalue)}
res['pearson_cn_expr']={'r':float(stats.pearsonr(c,e).statistic),'p':float(stats.pearsonr(c,e).pvalue)}

# 1 vs 2 Gaussian components ( bimodality of ERBB2 expression )
x=e.values.reshape(-1,1); bics={}
for k in (1,2,3):
    gm=GaussianMixture(k,random_state=0,n_init=5).fit(x); bics[k]=float(gm.bic(x))
gm2=GaussianMixture(2,random_state=0,n_init=10).fit(x)
res['gmm']={'bic':bics,'means':[float(v) for v in gm2.means_.ravel()],'weights':[float(v) for v in gm2.weights_],
            'sds':[float(np.sqrt(v)) for v in gm2.covariances_.ravel()]}
hi=gm2.means_.argmax(); cutoff=float((gm2.means_[0]+gm2.means_[1])/2)
res['gmm']['cutoff']=cutoff
res['gmm']['n_high']=int((e>cutoff).sum())
res['gmm']['pct_amp_in_high']=float(amp[e>cutoff].mean()*100)
res['gmm']['pct_amp_in_low']=float(amp[e<=cutoff].mean()*100)
res['gmm']['auc_expr_predict_amp']=float(roc_auc_score(amp,e))
res['gmm']['auc_expr_predict_IHCpos']=float(roc_auc_score((P['HER2_Final_Status_nature2012']=='Positive').astype(int),e)) if (P['HER2_Final_Status_nature2012']=='Positive').any() else None

# clinical associations (Fisher exact)
def fisher(tab,label):
    odds,p=stats.fisher_exact(tab)
    res[label]={'table':[[int(a) for a in row] for row in tab],'OR':float(odds),'p':float(p)}
ihc=P['HER2_Final_Status_nature2012']; valid=ihc.isin(['Positive','Negative'])
tab=pd.crosstab(amp[valid],ihc[valid]=='Positive').reindex(index=[False,True],columns=[False,True],fill_value=0).values
fisher(tab,'amplification_vs_IHC_HER2')
res['amplification_vs_IHC_HER2']['sensitivity']=float(tab[1,1]/tab[:,1].sum())
res['amplification_vs_IHC_HER2']['specificity']=float(tab[0,0]/tab[0,:].sum())
pam=P['PAM50Call_RNAseq']; pv=pam.notna()
tab=pd.crosstab(amp[pv],pam[pv]=='Her2').reindex(index=[False,True],columns=[False,True],fill_value=0).values
fisher(tab,'amplification_vs_PAM50_Her2')
er=P['ER_Status_nature2012']; ev=er.isin(['Positive','Negative'])
tab=pd.crosstab(amp[ev],er[ev]=='Positive').reindex(index=[False,True],columns=[False,True],fill_value=0).values
fisher(tab,'amplification_vs_ER_status')
res['expr_by_PAM50']=E.loc['ERBB2'].groupby(pam).agg(['median','mean','count']).round(3).to_dict()
res['auc_expr_PAM50_Her2']=float(roc_auc_score((pam[pv]=='Her2').astype(int),e[pv]))

# genome-wide specificity controls: cis CN-expression coupling and amp-associated expression
common=sorted(set(E.index)&set(C.index)); Ec=E.loc[common].astype(np.float32); Cc=C.loc[common].astype(np.float32)
Er=Ec.rank(axis=1).values; Cr=Cc.rank(axis=1).values
Er=Er-Er.mean(axis=1,keepdims=True); Cr=Cr-Cr.mean(axis=1,keepdims=True)
rho=(Er*Cr).sum(axis=1)/(np.sqrt((Er**2).sum(axis=1))*np.sqrt((Cr**2).sum(axis=1))+1e-12)
genes=np.array(common)
res['genomewide_cn_expr_corr']={'n_genes':len(genes),'ERBB2_rho':float(rho[list(genes).index('ERBB2')]),
  'percentile':float((rho<rho[list(genes).index('ERBB2')]).mean()*100),
  'n_genes_higher':int((rho>rho[list(genes).index('ERBB2')]).sum()),
  'median_rho':float(np.median(rho))}
res['top_cn_expr_genes']=dict(zip(genes[np.argsort(-rho)[:15]].tolist(),np.sort(rho)[::-1][:15].round(3).tolist()))
a=Ec.loc[:,amp.values].values; b=Ec.loc[:,nonamp.values].values
delta=a.mean(axis=1)-b.mean(axis=1)
i=list(genes).index('ERBB2')
res['genomewide_amp_expr_delta']={'ERBB2_delta_log2':float(delta[i]),'rank':int((delta>delta[i]).sum()+1),
 'n_genes':len(genes),'percentile':float((delta<delta[i]).mean()*100),
 'n_genes_bigger':int((delta>delta[i]).sum())}
res['top_amp_up_genes']=dict(zip(genes[np.argsort(-delta)[:25]].tolist(),np.sort(delta)[::-1][:25].round(3).tolist()))
for g in ['ERBB2','GRB7','STARD3','PGAP3','MIEN1','PPP1R1B','ERBB3','EGFR','ESR1','MKI67']:
    if g in Ec.index and g in Cc.index:
        j=list(genes).index(g)
        res.setdefault('amplicon_genes',{})[g]={'cn_expr_rho':float(rho[j]),'amp_expr_delta':float(delta[j]),
          'cn_amp_frac':float((Cc.loc[g].values==2).mean()),'median_expr_amp':float(np.median(Ec.loc[g].values[amp.values])),
          'median_expr_nonamp':float(np.median(Ec.loc[g].values[nonamp.values]))}

json.dump(res,open(OUT+'tcga_her2.json','w'),indent=2)
for k,v in res.items(): print(k, v if not isinstance(v,dict) or len(str(v))<700 else str(v)[:700])

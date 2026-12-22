import json,gzip
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
E=pd.read_pickle('gse125050_nrpkm.pkl'); meta=pd.read_csv('tables/gse125050_meta.csv',index_col=0)
mp=json.load(open('gse125050_entrez_symbol.json'))
L=np.log2(E+1); L.index=[mp.get(str(i),'NA_'+str(i)) for i in L.index]
L=L.groupby(level=0).mean()
L=L[meta.index]
print('L',L.shape,'columns match',list(L.columns)==list(meta.index))
genes=['GLS','GLS2','GFAP','AQP4','VIM','CD44','C3','SERPINA3','ALDH1L1','SLC1A3','SLC1A2','GLUL','SLC17A7','SLC17A6','GRIA2','GRIN2B','RBFOX3','SNAP25','C1QA','PECAM1','CLDN5']
print('genes present',[(g,g in L.index) for g in genes])
L.to_pickle('gse125050_log2.pkl')
g=L.loc['GLS']
print('\n=== GLS log2(nRPKM+1) by cell type')
print(pd.DataFrame({'v':g,'cell':meta['cell'],'braak':meta.braak,'dx':meta.dx}).groupby('cell').v.agg(['count','mean','std','median','min','max']).to_string())
print('\n=== purity markers by cell type')
for m in ['GFAP','SLC17A7','PECAM1','C1QA']:
    if m in L.index: print(m,pd.DataFrame({'v':L.loc[m],'cell':meta['cell']}).groupby('cell').v.mean().round(2).to_dict())

D=pd.DataFrame({'g':g,'braak':meta.braak,'cell':meta['cell'],'dx':meta.dx,'age':meta.age,'sex':(meta.Sex=='Male').astype(float),'pmi':meta.pmi,'apoe4':meta.apoe4,'donor':meta.inventory_patient_id})
D['ad']=(D.dx=='AD').astype(int)
print('\n=== cell-type-specific GLS ~ Braak (Spearman, cov-adjusted OLS, AD vs control)')
for c in ['neuron','astrocyte','endothelial','myeloid']:
    d=D[D.cell==c].copy()
    for col in ['age','pmi','apoe4']:
        d[col]=(d[col]-d[col].mean())/d[col].std()
    m=smf.ols('g ~ braak + age + sex + pmi + apoe4',data=d).fit()
    sp=stats.spearmanr(d.g,d.braak)
    a=d[d.ad==1].g.values; ctr=d[d.ad==0].g.values
    tt=stats.ttest_ind(a,ctr,equal_var=False)
    print(c,'n',len(d),'rho',round(sp.statistic,3),'p',round(sp.pvalue,4),'beta_braak',round(m.params['braak'],4),'t',round(m.tvalues['braak'],3),'p',round(m.pvalues['braak'],4),
          '| ADmean',round(a.mean(),3),'ctrlmean',round(ctr.mean(),3),'delta',round(a.mean()-ctr.mean(),3),'Welch t',round(tt.statistic,3),'p',round(tt.pvalue,4),'MWU p',round(stats.mannwhitneyu(a,ctr).pvalue,4))
print('\n=== GLS mean by Braak x cell')
print(D.pivot_table(index='braak',columns='cell',values='g',aggfunc=['mean','count']).round(2).to_string())
# mixed model with donor random intercept and cell x braak interaction
D2=D.dropna(subset=['age','pmi','apoe4']).copy()
for col in ['age','pmi','apoe4']: D2[col]=(D2[col]-D2[col].mean())/D2[col].std()
mm=smf.mixedlm('g ~ braak * C(cell) + age + sex + pmi + apoe4',data=D2,groups=D2.donor).fit()
print('\n=== mixed model (donor random intercept)');print(mm.summary().tables[1].to_string())
# genome-wide rank of GLS for Braak trend within each cell type
for c in ['neuron','astrocyte','all']:
    d=D if c=='all' else D[D.cell==c]
    sub=L[d.index]
    rr=sub.apply(lambda v: stats.spearmanr(v,d.braak).statistic,axis=1)
    rr=rr.replace([np.inf,-np.inf],np.nan).dropna()
    print('genome-wide',c,'n',len(rr),'GLS rho',round(rr.get('GLS',np.nan),3),'percentile',round((rr<rr.get('GLS',np.nan)).mean(),3),'top genes',rr.nlargest(4).round(3).to_dict())
# astrocyte reactivity module (mean z of markers oriented by GFAP) and glutamate module
AST=['GFAP','AQP4','VIM','CD44','C3','SERPINA3','ALDH1L1','SLC1A3','SLC1A2','GLUL','GJA1','SOX9','S100B','C4A','LCN2','CHI3L1','HGF','OSMR','STAT3','TIMP1','CLU','CP']
GLU=['SLC1A2','SLC1A3','SLC17A7','SLC17A6','GLS','GLS2','GLUD1','GLUL','GRIN1','GRIN2A','GRIN2B','GRIA1','GRIA2','GRM3','GRM5','GAD1','GAD2','DLG4','CAMK2A']
for name,gs in [('astro_reactivity',AST),('glutamate_handling',GLU)]:
    gs=[x for x in gs if x in L.index]
    Z=L.loc[gs].T; Z=(Z-Z.mean())/Z.std()
    load=Z.corrwith(Z['GFAP'] if 'GFAP' in gs else Z[gs[0]])
    score=(Z*load).mean(axis=1)
    score.name=name; score.to_csv(f'tables/gse125050_{name}_score.csv')
    print('\n===',name,'n genes',len(gs),'corr with GLS (all samples)',round(stats.pearsonr(score,g)[0],3),'with braak',round(stats.spearmanr(score,D.braak)[0],3))
    for c in ['astrocyte','neuron']:
        d=D[D.cell==c]
        s=score[d.index]
        print(' ',c,'n',len(d),'score~braak rho,p',np.round(stats.spearmanr(s,d.braak),4),'score~GLS r,p',np.round(stats.pearsonr(s,d.g),4),
              'AD vs ctrl score delta',round(s[d.ad==1].mean()-s[d.ad==0].mean(),3))
    print('  individual genes vs GLS in astrocytes:',{x:round(stats.pearsonr(L.loc[x,D[D.cell=='astrocyte'].index],D[D.cell=='astrocyte'].g)[0],3) for x in gs[:12]})
# AD vs control differential expression signature per cell type, for LINCS reversal
for c in ['neuron','astrocyte','endothelial','myeloid','all']:
    idx=D.index if c=='all' else D[D.cell==c].index
    a=L[D.loc[idx][D.loc[idx].ad==1].index]; b=L[D.loc[idx][D.loc[idx].ad==0].index]
    t,p=stats.ttest_ind(a,b,axis=1,equal_var=False)
    s=pd.DataFrame({'t':t,'p':p},index=L.index)
    s['logFC']=a.mean(axis=1)-b.mean(axis=1)
    s.to_csv(f'tables/gse125050_ADvsCtrl_{c}.csv')
    print('signature',c,'n',len(idx),'sig p<0.01',int((s.p<0.01).sum()),'GLS t',round(s.loc['GLS','t'],3) if 'GLS' in s.index else None)

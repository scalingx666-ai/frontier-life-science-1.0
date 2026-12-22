import numpy as np,pandas as pd
from scipy import stats
import statsmodels.api as sm
from sklearn.decomposition import PCA
L=pd.read_csv('tables/gse106241_gene_log2.csv',index_col=0)
meta=pd.read_csv('tables/gse106241_meta.csv',index_col=0)
res=pd.read_csv('tables/gse106241_stage_ols.csv',index_col=0)
X=pd.read_csv('GSE106241_matrix.csv.gz',index_col=0)
plat=pd.read_csv('gpl24170_data.txt',sep='\t',comment='#',low_memory=False,skiprows=11) if False else None
pt=open('gpl24170_data.txt',errors='replace').read().split('!platform_table_begin\n')[1].split('!platform_table_end')[0]
import io
plat=pd.read_csv(io.StringIO(pt),sep='\t',low_memory=False)
print('=== GLS probes')
pr=plat[plat.GeneSymbol=='GLS']
print(pr[['ID','Chromosome','Start','Stop','GB_ACC','SPOT_ID','SEQUENCE']].to_string())
lp=np.log2(X.loc[pr.ID]+1)
for pid in lp.index:
    v=lp.loc[pid]
    print(pid,'spearman',stats.spearmanr(v,meta.braak),'pearson',stats.pearsonr(v,meta.braak),'mean',v.mean())
    for c in ['age','rin','apoe4','ab42']:
        print('   ',c,stats.spearmanr(v,meta[c],nan_policy='omit'))
print('covariate vs braak',{c:stats.spearmanr(meta[c],meta.braak,nan_policy='omit') for c in ['age','sex','rin','apoe4','ab42']})

# cov-adjusted partial correlation helper
cov=meta[['age','sex','rin','apoe4']].copy(); cov=(cov-cov.mean())/cov.std()
C=sm.add_constant(pd.concat([pd.Series(meta.braak.values,name='braak'),cov.reset_index(drop=True)],axis=1))
def resid(v): return sm.OLS(np.asarray(v,float),C.values).fit().resid
def partial(a,b): return stats.pearsonr(resid(a),resid(b))
gls=L.loc['GLS']; rb=resid(meta.braak.values)

AST=['GFAP','AQP4','VIM','CD44','C3','SERPINA3','ALDH1L1','SLC1A3','SLC1A2','GLUL','GJA1','SOX9','S100B','C4A','LCN2','CHI3L1','HGF','OSMR','STAT3','TIMP1','ITGB5','FAM107A','A2M','CP','CLU']
GLU=['SLC1A2','SLC1A3','SLC17A7','SLC17A6','GLS','GLS2','GLUD1','GLUD2','GLUL','GRIN1','GRIN2A','GRIN2B','GRIA1','GRIA2','GRIK2','GRM3','GRM5','GAD1','GAD2','SLC1A1','SLC1A6','SLC7A11','SLC38A1','DLG4','CAMK2A']
sets={'astro_reactivity':AST,'glutamate_handling':GLU}
mods={}
for name,genes in sets.items():
    gs=[g for g in genes if g in L.index]
    print('\n===',name,'genes present',len(gs),gs)
    M=L.loc[gs].T
    M=(M-M.mean())/M.std()
    pc=PCA(1).fit(M)
    eig=pd.Series(pc.transform(M).ravel(),index=L.columns)
    if eig.corr(gls)<0: eig=-eig  # orient to GLS by convention (report sign explicitly later)
    mods[name]=eig
    print('PC1 var explained',pc.explained_variance_ratio_[0],'loadings',dict(zip(gs,pc.components_[0].round(2))))
    print('eigengene vs braak: spearman',stats.spearmanr(eig,meta.braak),'partial(cov+braak resid)',partial(eig,meta.braak))
    print('eigengene vs GLS: pearson',stats.pearsonr(eig,gls),'partial(covs)',partial(eig,gls))
    for g in gs:
        print(' ',g,'vs braak beta/t/p',res.loc[g,['beta','t','p','q']].round(4).to_dict(),'vs GLS r',round(stats.pearsonr(L.loc[g],gls)[0],3),'partial',round(partial(L.loc[g],gls)[0],3))
    mods[name].to_csv(f'tables/gse106241_{name}_eigengene.csv')
# module scores alternative: mean z of markers (oriented by correlation with PC1)
print('\n=== residualized GLS vs braak partial correlation',partial(gls,meta.braak))
print('=== GLS vs ab42 partial',stats.spearmanr(gls,meta.ab42,nan_policy='omit'))

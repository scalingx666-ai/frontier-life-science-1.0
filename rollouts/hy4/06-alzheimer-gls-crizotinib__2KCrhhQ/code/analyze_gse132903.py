import gzip,io,re
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
f='GSE132903_series_matrix.txt.gz'
lines=gzip.open(f,'rt',errors='replace').read().splitlines()
meta={}
for l in lines:
    if l.startswith('!Sample_geo_accession'): meta['gsm']=[x.strip('"') for x in l.split('\t')[1:]]
    if l.startswith('!Sample_title'): meta['title']=[x.strip('"') for x in l.split('\t')[1:]]
    if l.startswith('!Sample_characteristics_ch1'):
        v=[x.strip('"') for x in l.split('\t')[1:]]
        k=v[0].split(': ')[0]; meta[k]=[x.split(': ',1)[1] for x in v]
M=pd.DataFrame(meta).set_index('gsm')
M['ad']=(M.diagnosis=='AD').astype(int)
M['sex']=(M.Sex=='male').astype(int)
M['age']=pd.to_numeric(M['expired_age (years)'].replace('90+','90'),errors='coerce')
print('META',M.shape,'ad',M.ad.value_counts().to_dict(),'age',M.age.describe().round(1).to_dict())
start=[i for i,l in enumerate(lines) if l.startswith('!series_matrix_table_begin')][0]
end=[i for i,l in enumerate(lines) if l.startswith('!series_matrix_table_end')][0]
print('table lines',start,end)
tab='\n'.join(lines[start+1:end])
X=pd.read_csv(io.StringIO(tab),sep='\t',index_col=0,low_memory=False)
print('X',X.shape,'NA',X.isna().sum().sum(),'min',np.nanmin(X.values),'max',np.nanmax(X.values))
print('cols match',len(X.columns),list(X.columns)[:2],M.index[:2])
# platform
pt=open('gpl10558_data.txt',errors='replace').read().split('!platform_table_begin\n')[1].split('!platform_table_end')[0]
P=pd.read_csv(io.StringIO(pt),sep='\t',low_memory=False)
print('PLATFORM',P.shape,P.columns.tolist()[:20])
sym=pd.Series(P['Symbol'].fillna(P['ILMN_Gene']).values,index=P['ID'].astype(str)).to_dict()
X['sym']=[sym.get(str(i),'') for i in X.index]
print('mapped probes',sum(X.sym!=''),'unique symbols',X[X.sym!=''].sym.nunique())
G=X[X.sym!=''].groupby('sym')[M.index].mean()
print('GENES',G.shape)
res=pd.read_csv('tables/gse106241_stage_ols.csv',index_col=0)
# AD vs ND genome-wide t tests and covariate-adjusted OLS
A=G[M[M.ad==1].index]; B=G[M[M.ad==0].index]
t,p=stats.ttest_ind(A,B,axis=1,equal_var=False)
S=pd.DataFrame({'t':t,'p':p,'logFC':A.mean(axis=1)-B.mean(axis=1)},index=G.index)
S['q']=multipletests(S.p,method='fdr_bh')[1]
print('genome wide q<0.05',int((S.q<0.05).sum()),'of',len(S))
print('GLS',S.loc['GLS'].round(5).to_dict(),'percentile of t',round((S.t<S.loc['GLS','t']).mean(),3))
print('TOP up',S.sort_values('t',ascending=False).head(8)[['t','p','q','logFC']].round(4).to_string())
ASTM=['GFAP','AQP4','VIM','CD44','C3','SERPINA3','ALDH1L1','SLC1A3','SLC1A2','GLUL','GJA1','SOX9','S100B','C4A','LCN2','CHI3L1','HGF','OSMR','STAT3','TIMP1','CLU','CP']
present=[x for x in ASTM if x in G.index]
print('\n=== astrocyte markers AD vs ND (positive t = up in AD)')
print(S.loc[present][['t','p','q','logFC']].round(4).to_string())
# GLS adjusted OLS
d=pd.DataFrame({'y':G.loc['GLS'],'ad':M.ad,'age':M.age,'sex':M.sex})
d[['age']]=(d[['age']]-d['age'].mean())/d['age'].std()
m=sm.OLS(d.y,sm.add_constant(d.drop(columns='y'))).fit()
print('\nGLS adj OLS',m.params.round(4).to_dict(),'p',m.pvalues.round(4).to_dict())
# module eigengene
Z=G.loc[present].T; Z=(Z-Z.mean())/Z.std()
from sklearn.decomposition import PCA
pc=PCA(1).fit(Z); eig=pd.Series(pc.transform(Z).ravel(),index=G.columns)
if eig.corr(G.loc['GFAP'])<0: eig=-eig
print('astro PC1 var',pc.explained_variance_ratio_[0],'vs AD t',stats.ttest_ind(eig[M.ad==1],eig[M.ad==0],equal_var=False),'vs GLS r',stats.pearsonr(eig,G.loc['GLS']))
S.to_csv('tables/gse132903_ADvsND.csv')
G.to_pickle('gse132903_genes.pkl')
M.to_csv('tables/gse132903_meta.csv')

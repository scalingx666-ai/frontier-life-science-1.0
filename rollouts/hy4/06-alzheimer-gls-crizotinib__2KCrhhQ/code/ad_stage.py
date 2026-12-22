import re,json,gzip,io
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

# metadata
txt=open('gse106241_all.txt',errors='replace').read()
blocks=txt.split('^SAMPLE = ')[1:]
meta=[]
for b in blocks:
    d={'gsm':re.search(r'!Sample_geo_accession = (\S+)',b).group(1),
       'title':re.search(r'!Sample_title = (\S+)',b).group(1)}
    for line in re.findall(r'!Sample_characteristics_ch1 = ([^\n\r]+)',b):
        k,v=line.split(': ',1)
        k=k.split(' (')[0]
        d[k]=v
    meta.append(d)
meta=pd.DataFrame(meta).set_index('title')
for c in ['braak stage','age','sex','rna quality','apoe','amyloid-beta 42 levels']:
    meta[c]=pd.to_numeric(meta[c],errors='coerce')
meta=meta.rename(columns={'braak stage':'braak','age':'age','sex':'sex','rna quality':'rin','apoe':'apoe4','amyloid-beta 42 levels':'ab42'})
print('META',meta.shape,'braak counts',meta.braak.value_counts().sort_index().to_dict())

# platform
pt=open('gpl24170_data.txt',errors='replace').read().split('!platform_table_begin\n')[1].split('!platform_table_end')[0]
plat=pd.read_csv(io.StringIO(pt),sep='\t',low_memory=False)
print('PLATFORM',plat.shape,plat.columns.tolist(),'genes',plat.GeneSymbol.nunique())
p2g=dict(zip(plat.ID,plat.GeneSymbol.fillna('')))

# expression
X=pd.read_csv('GSE106241_matrix.csv.gz',index_col=0)
print('MATRIX',X.shape,'NA',X.isna().sum().sum(),'min',X.min().min(),'median',np.median(X.values))
L=np.log2(X+1)
print('samples match',list(X.columns)==list(meta.index) or set(X.columns)==set(meta.index))
L=L[meta.index]
L['gene']=[p2g.get(i,'') for i in L.index]
print('probes with gene',sum(L.gene!=''),'unique genes',L[L.gene!=''].gene.nunique())

def gene_expr(g):
    s=L[L.gene==g].drop(columns='gene')
    return s
for g in ['GLS','GLS2','GFAP','SLC1A2','GLUL','C3','AQP4','VIM','SERPINA3','CD44','SLC1A3','GRIN2B','SLC17A7','ALDH1L1']:
    s=gene_expr(g)
    print('GENE',g,'nprobes',len(s),'medianIntensity',float(np.median(X.loc[s.index].values)) if len(s) else None)

# gene-level: mean of log2 probes (centred per probe)
G=L[L.gene!=''].groupby('gene').mean()
G=G.loc[:,meta.index]
print('GENE MATRIX',G.shape)
cov=meta[['age','sex','rin','apoe4']].copy()
cov=(cov-cov.mean())/cov.std()
def ols(gene,extra=None):
    y=G.loc[gene].values
    df=pd.DataFrame({'y':y,'braak':meta.braak.values})
    for c in cov.columns: df[c]=cov[c].values
    m=sm.OLS(df.y,sm.add_constant(df.drop(columns='y'))).fit()
    return m.params['braak'],m.tvalues['braak'],m.pvalues['braak'],m.rsquared

res=[]
for g in G.index:
    b,t,p,r2=ols(g)
    sp=stats.spearmanr(G.loc[g],meta.braak)
    res.append((g,b,t,p,r2,sp.statistic,sp.pvalue))
res=pd.DataFrame(res,columns=['gene','beta','t','p','r2','rho','rho_p']).set_index('gene')
res['q']=multipletests(res.p,method='fdr_bh')[1]
print('GENOMEWIDE: n',len(res),'sig q<0.05',sum(res.q<0.05),'p<0.05',sum(res.p<0.05))
print('GLS:',res.loc['GLS'].to_dict(),'rank beta',int((res.beta>res.loc['GLS','beta']).sum())+1,'of',len(res))
print('TOP up',res.sort_values('t',ascending=False).head(10)[['beta','t','p','q']].to_string())
print('TOP down',res.sort_values('t').head(10)[['beta','t','p','q']].to_string())
# permutation test for GLS trend (shuffle braak labels, covariate-adjusted t)
y=G.loc['GLS'].values; C=sm.add_constant(pd.concat([pd.Series(meta.braak.values,name='braak'),cov.reset_index(drop=True)],axis=1)).values
rng=np.random.default_rng(42)
obs=abs(sm.OLS(y,C).fit().tvalues[1]); null=[]
for k in range(20000):
    C2=C.copy(); C2[:,1]=rng.permutation(C2[:,1])
    null.append(abs(sm.OLS(y,C2).fit().tvalues[1]))
print('GLS permutation p',(sum(np.array(null)>=obs)+1)/(len(null)+1),'obs t',obs)
# early vs late
y=G.loc['GLS'].values
e=y[meta.braak.values<=2]; l=y[meta.braak.values>=5]
print('GLS early<=2 n',len(e),'mean',e.mean(),'late>=5 n',len(l),'mean',l.mean(),'delta',l.mean()-e.mean(),
      'Welch',stats.ttest_ind(l,e,equal_var=False),'d',(l.mean()-e.mean())/np.sqrt((l.var()+e.var())/2))
# GLS per stage
print('GLS mean by braak',G.loc['GLS'].groupby(meta.braak.values).agg(['mean','std','count']).to_string())
G.to_csv('tables/gse106241_gene_log2.csv')
res.to_csv('tables/gse106241_stage_ols.csv')
meta.to_csv('tables/gse106241_meta.csv')

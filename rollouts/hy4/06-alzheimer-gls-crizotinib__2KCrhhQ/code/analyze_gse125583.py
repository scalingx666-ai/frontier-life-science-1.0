import gzip,glob,os,json
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
f='GSE125583_series_matrix.txt.gz'; lines=gzip.open(f,'rt',errors='replace').read().splitlines()
meta={}
for l in lines:
    if l.startswith('!Sample_geo_accession'): meta['gsm']=[x.strip('"') for x in l.split('\t')[1:]]
    if l.startswith('!Sample_title'): meta['title']=[x.strip('"') for x in l.split('\t')[1:]]
    if l.startswith('!Sample_characteristics_ch1'):
        v=[x.strip('"') for x in l.split('\t')[1:]]; k=v[0].split(': ')[0]
        meta[k]=[x.split(': ',1)[1] for x in v]
M=pd.DataFrame(meta).set_index('gsm')
roman={'0':0,'I':1,'II':2,'III':3,'IV':4,'V':5,'VI':6}
M['braak']=M['braak.score'].map(roman); M['ad']=(M.diagnosis=="Alzheimer's disease").astype(int)
M['sex']=(M.Sex=='M').astype(float); M.loc[M.Sex=='NA','sex']=np.nan
M.loc[M.sex.isna(),'sex']=M.sex.mean()
M['age']=pd.to_numeric(M['age'],errors='coerce')
print('META',M.shape,'ad',M.ad.value_counts().to_dict(),'braak',M.braak.value_counts().sort_index().to_dict())
files=sorted(glob.glob('gse125583/*.tsv.gz'))
E=pd.DataFrame({os.path.basename(x).split('_')[0]:pd.read_csv(x,sep='\t',comment='#',index_col=0)['VALUE'] for x in files})
print('E',E.shape,'NA',E.isna().sum().sum())
mp=json.load(open('gse125050_entrez_symbol.json'))
L=np.log2(E+1); L.index=[mp.get(str(i),'NA_'+str(i)) for i in L.index]; L=L.groupby(level=0).mean()
L=L[M.index]
print('L',L.shape,'columns match',list(L.columns)==list(M.index))
g=L.loc['GLS']
D=pd.DataFrame({'g':g,'braak':M.braak,'ad':M.ad,'age':M.age,'sex':M.sex})
for c in ['age','sex']: D[c]=(D[c]-D[c].mean())/D[c].std()
D=D.dropna()
L=L[D.index]
g=g[D.index]
print('analysis n after dropna',len(D))
print('\n=== GLS vs Braak')
print('Spearman',stats.spearmanr(D.g,D.braak),'Pearson',stats.pearsonr(D.g,D.braak))
m=sm.OLS(D.g,sm.add_constant(D.drop(columns='g'))).fit()
print(m.params.round(4).to_dict(),'p',m.pvalues.round(5).to_dict(),'t',m.tvalues.round(3).to_dict())
a=D[D.ad==1].g; c=D[D.ad==0].g
print('AD vs ctrl mean',a.mean(),c.mean(),'delta',a.mean()-c.mean(),'Welch',stats.ttest_ind(a,c,equal_var=False),'MWU',stats.mannwhitneyu(a,c))
print('GLS mean by braak',D.groupby('braak').g.agg(['mean','std','count']).round(3).to_string())
# permutation test for adjusted braak t
C=sm.add_constant(D.drop(columns='g')).values; rng=np.random.default_rng(19); obs=abs(sm.OLS(D.g.values,C).fit().tvalues[1]); null=[]
for k in range(10000):
    C2=C.copy(); C2[:,1]=rng.permutation(C2[:,1]); null.append(abs(sm.OLS(D.g.values,C2).fit().tvalues[1]))
print('permutation p',(np.sum(np.array(null)>=obs)+1)/(len(null)+1),'obs t',obs)
# genome-wide AD vs ctrl and braak trend rank
A=L[D[D.ad==1].index]; B=L[D[D.ad==0].index]
t,p=stats.ttest_ind(A,B,axis=1,equal_var=False)
S=pd.DataFrame({'t':t,'p':p,'logFC':A.mean(axis=1)-B.mean(axis=1)},index=L.index)
S['q']=multipletests(S.p,method='fdr_bh')[1]
print('\n=== genome-wide AD vs Ctrl: q<0.05',int((S.q<0.05).sum()),'of',len(S))
print('GLS',S.loc['GLS'].round(5).to_dict(),'t percentile',round((S.t<S.loc['GLS','t']).mean(),3))
rr=pd.Series({i:stats.spearmanr(v,D.braak).statistic for i,v in L.iterrows()}).replace([np.inf,-np.inf],np.nan).dropna()
print('GLS braak rho genome-wide percentile',round((rr<rr['GLS']).mean(),3),'rho',round(rr['GLS'],3))
AST=['GFAP','AQP4','VIM','CD44','C3','SERPINA3','ALDH1L1','SLC1A3','SLC1A2','GLUL','GJA1','SOX9','S100B','C4A','LCN2','CHI3L1','HGF','OSMR','STAT3','TIMP1','CLU','CP']
present=[x for x in AST if x in L.index]
print('\n=== astrocyte/glutamate genes AD vs ctrl and Braak')
print(pd.DataFrame({'t_AD':S.loc[present,'t'],'q_AD':S.loc[present,'q'],'logFC_AD':S.loc[present,'logFC'],'rho_braak':rr[present],'r_GLS':[stats.pearsonr(L.loc[x],g)[0] for x in present]}).round(3).to_string())
Z=L.loc[present].T; Z=(Z-Z.mean())/Z.std()
load=Z.corrwith(Z['GFAP']); score=(Z*load).mean(axis=1)
print('\nastro score vs braak',stats.spearmanr(score,D.braak),'vs GLS',stats.pearsonr(score,g),'AD vs ctrl',stats.ttest_ind(score[D.ad==1],score[D.ad==0],equal_var=False))
C=sm.add_constant(D.drop(columns='g')).values
rg=sm.OLS(g.values,C).fit().resid; rs=sm.OLS(score.values,C).fit().resid
print('partial (age,sex,braak,ad) GLS~astro score',stats.pearsonr(rg,rs))
S.to_csv('tables/gse125583_ADvsCtrl.csv'); L.to_pickle('gse125583_log2.pkl'); M.loc[D.index].to_csv('tables/gse125583_meta.csv')

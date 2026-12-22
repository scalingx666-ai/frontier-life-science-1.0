import gzip, pandas as pd, numpy as np, statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests
D='/app/data/ftp/'
meta={}; start=None
with gzip.open(D+'GSE5281_matrix.gz','rt',errors='replace') as fh:
    for i,l in enumerate(fh):
        if l.startswith('!series_matrix_table_begin'): start=i; break
        if l.startswith('!Sample_'):
            p=l.rstrip('\n').split('\t'); meta.setdefault(p[0],[]).append([v.strip('"') for v in p[1:]])
df=pd.read_csv(D+'GSE5281_matrix.gz',sep='\t',skiprows=start+1,compression='gzip',low_memory=False).set_index('ID_REF')
df=df[~df.index.astype(str).str.startswith('!')]
print('expr',df.shape,'sample cols',len(meta['!Sample_geo_accession'][0]))
ann={}
with gzip.open(D+'GPL570.annot.gz','rt',errors='replace') as fh:
    for l in fh:
        if l.startswith('!platform_table_begin'): break
    heads=fh.readline().rstrip('\n').split('\t'); idx=heads.index('Gene symbol')
    for l in fh:
        if l.startswith('!platform_table_end'): break
        p=l.rstrip('\n').split('\t')
        if len(p)>idx: ann[p[0]]=p[idx]
sym={str(k):ann.get(str(k),'') for k in df.index}
print('MAPT probes',[k for k,v in sym.items() if 'MAPT' in v.split(' /// ')])
chars=meta['!Sample_characteristics_ch1']
def ch(j): return [c.split(': ',1)[-1].replace('\xa0',' ').strip() for c in chars[j]]
S=pd.DataFrame({'gsm':meta['!Sample_geo_accession'][0],'disease':ch(8),'region':ch(4),'sex':ch(9),'age':[float(x.split()[0].lstrip('>')) for x in ch(11)]})
print(S.groupby(['disease','region']).size().to_dict()); print(S.head(3).to_string())
X=df[S.gsm.tolist()].astype(float)
print('raw value range',float(X.values.min()),float(X.values.max()),'median',float(np.median(X.values)))
X=np.log2(X.clip(lower=1)+1)
S['region']=S.region.replace({'Posterior Singulate':'Posterior Cingulate','Posterior cingulate':'Posterior Cingulate'})
# design: AD + age + sex + region dummies
Dm=pd.get_dummies(S[['region']],drop_first=True).astype(float)
design=pd.concat([pd.Series(np.ones(len(S)),index=S.index,name='const'),(S.disease.str.lower()!='normal').astype(float).rename('AD'),(S.sex.str.lower()=='male').astype(float).rename('sexM'),S.age.rename('age')/10,Dm],axis=1)
Y=X.values.T; Yc=Y-Y.mean(0)
B=np.linalg.lstsq(design.values,Yc,rcond=None)[0]
resid=Yc-design.values@B; dof=len(design)-design.shape[1]
se=np.sqrt((resid**2).sum(0)/dof*np.linalg.inv(design.values.T@design.values)[1,1])
t=B[1]/se; p=2*stats.t.sf(abs(t),dof); q=multipletests(np.nan_to_num(p,nan=1),method='fdr_bh')[1]
res=pd.DataFrame({'probe':X.index,'symbol':[sym[k] for k in X.index],'log2FC_AD':B[1],'p':p,'q':q})
res.to_csv('/app/analysis/tables/GSE5281_AD_vs_control.csv',index=False)
print('AD FDR<0.05',(q<0.05).sum(),'FDR<0.1',(q<0.1).sum(),'n nominal',(p<0.05).sum())
for g in ['MAPT','SNAP25','SYT1','RBFOX3','MAP2','NEFL','GFAP','AQP4','GSK3B','PDE5A','APP','APOE']:
    z=res[res.symbol.str.split(' /// ').apply(lambda x:g in x)]
    if len(z): print('GENE',g,z[['probe','log2FC_AD','p','q']].to_string(index=False))
print('TOP',res.nsmallest(10,'p')[['probe','symbol','log2FC_AD','p','q']].to_string(index=False))
# independent convergence: overlap of AD DE genes with top nominal Braak trend genes from GSE131617
tr=pd.read_csv('/app/analysis/tables/GSE131617_braak_trend.csv')
braak_top=set(tr.nsmallest(500,'p').symbol.dropna().astype(str))
ad_top=set(g for s in res[res.q<0.05].symbol for g in s.split(' /// ') if g)
print('Braak top500 symbols',len(braak_top),'AD DE symbols',len(ad_top),'overlap',len(braak_top&ad_top))
print('hypergeom overlap p',stats.hypergeom.sf(len(braak_top&ad_top)-1,len(set(g for s in res.symbol for g in s.split(' /// ') if g)),len(ad_top),len(braak_top)))

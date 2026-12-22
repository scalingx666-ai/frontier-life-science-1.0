import pandas as pd, numpy as np, gzip, re, statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests
D='/app/data/ftp/'
# counts
x=pd.read_excel(D+'GSE254742_raw_counts.xlsx',sheet_name='raw_counts')
x=x.rename(columns={'Entrez Gene ID':'entrez'})
x['entrez']=pd.to_numeric(x['entrez'],errors='coerce')
x=x.dropna(subset=['entrez']); x['entrez']=x['entrez'].astype(int)
counts=x.set_index('entrez')
print('counts shape',counts.shape,'total lib sizes',counts.sum().to_dict())
# metadata
meta={}
with gzip.open(D+'GSE254742_series_matrix.txt.gz','rt') as f:
    for line in f:
        if line.startswith('!Sample_'):
            p=line.rstrip('\n').split('\t'); meta[p[0]]=[v.strip('"') for v in p[1:]]
for k in ['!Sample_title','!Sample_geo_accession','!Sample_characteristics_ch1']:
    print(k,meta.get(k))
titles=meta['!Sample_title']; smp=meta['!Sample_geo_accession']
dose=np.array([0 if 'DMSO' in t else int(re.search(r'sildenafil (\d+)',t).group(1)) for t in titles])
batch=np.array([1 if t.endswith('_1') else 2 for t in titles])
print('dose',dose,'batch',batch,'cols',list(counts.columns))
# gene map
u=pd.read_csv('/app/data/uniprot_human.tsv',sep='\t',dtype=str).fillna('')
mapping={}
for _,r in u.iterrows():
    sym=(r['Gene Names'].split()[0] if r['Gene Names'] else r['Entry Name'])
    for g in str(r['GeneID']).split(';'):
        if g.strip().isdigit(): mapping.setdefault(int(g),sym)
counts['symbol']=[mapping.get(i,'') for i in counts.index]
print('mapped symbols',(counts.symbol!='').sum())
# CPM & log
lib=counts[list(counts.columns[:-1])].sum()
cpm=counts[list(counts.columns[:-1])].div(lib,axis=1)*1e6
keep=(cpm>=1).sum(axis=1)>=4
lg=np.log2(cpm[keep]+1)
print('genes kept',lg.shape)
# linear model logCPM ~ dose(per 10uM) + batch
X=sm.add_constant(np.column_stack([dose/10., (batch==2).astype(float)]))
res=[]
M=lg.values
Y=(M-M.mean(axis=1,keepdims=True))
B=np.linalg.lstsq(X,Y.T,rcond=None)[0]  # 3 x genes
pred=X@B
sse=((Y.T-pred)**2).sum(axis=0)
df=len(dose)-X.shape[1]
se=np.sqrt(sse/df*np.linalg.inv(X.T@X)[1,1])
t=B[1]/se
p=2*stats.t.sf(np.abs(t),df)
q=multipletests(p,method='fdr_bh')[1]
res=pd.DataFrame({'entrez':lg.index,'symbol':counts.loc[lg.index,'symbol'].values,'slope_per10uM':B[1],'t':t,'p':p,'q':q})
res=res.sort_values('p')
res.to_csv('/app/analysis/tables/GSE254742_dose_trend.csv',index=False)
print('n q<0.05',(res.q<0.05).sum(),'n q<0.1',(res.q<0.1).sum())
print('top up',res[res.slope_per10uM>0].head(15).to_string(index=False))
print('top down',res[res.slope_per10uM<0].head(15).to_string(index=False))
genes=['MAPT','PDE5A','PDE5B','PRKG1','PRKG2','GUCY1A1','GUCY1B1','GSK3B','CDK5','CDK5R1','MARK1','MARK2','MARK3','MARK4','PPP2CA','APP','BACE1','PSEN1','APOE','SNAP25','SYT1','RBFOX3','MAP2','NEFL','GFAP','AQP4','CREB1','NOS1','NOS3','KCNB1']
for g in genes:
    z=res[res.symbol==g]
    if len(z): print('GENE',g,z.iloc[0][['entrez','slope_per10uM','p','q']].to_dict())
    else: print('GENE',g,'absent')
# permutation test for MAPT trend (within-batch shuffles)
mapt=lg.loc[counts.index[counts.symbol=='MAPT'][0]].values
obs=np.corrcoef(dose,mapt)[0,1]
rng=np.random.default_rng(0); null=[]
for i in range(20000):
    d=dose.copy()
    for b in (1,2):
        idx=np.where(batch==b)[0]; d[idx]=rng.permutation(d[idx])
    null.append(np.corrcoef(d,mapt)[0,1])
null=np.array(null)
print('MAPT dose Pearson r',obs,'permutation p(>=|r|)',(np.abs(null)>=abs(obs)).mean())
print('MAPT log2CPM',np.round(mapt,3).tolist())
# output normalized matrix
lg2=lg.copy(); lg2.columns=smp
lg2.to_csv('/app/analysis/tables/GSE254742_logCPM.csv')

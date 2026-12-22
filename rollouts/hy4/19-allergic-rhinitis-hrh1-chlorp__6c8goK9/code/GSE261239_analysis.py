import pandas as pd, numpy as np, ast, gzip
from scipy import stats
from pathlib import Path
samples=pd.read_csv('analysis/GSE261239_samples.csv')
samples['sample_id']=samples.descriptions.map(lambda x: ast.literal_eval(x)[0])
samples['individual']=samples.title.str.split(';').str[0]
samples['visit']=samples.title.str.split(';').str[1]
samples['group']=samples['disease state'].map({'Allergic':'allergic','Non-allergic':'nonallergic'})
samples.to_csv('analysis/GSE261239_samples_parsed.csv',index=False)
print('sample table',samples.groupby(['group','treatment','time point']).size().to_string())
print('individuals',samples.groupby('group').individual.nunique().to_dict())

def readcounts(path):
 d=pd.read_csv(path,sep='\t',low_memory=False)
 d=d.rename(columns={c:c.replace('"','') for c in d.columns})
 d['ENSG']=d.ENSG.astype(str).str.split('.').str[0]
 d=d.drop_duplicates('ENSG')
 return d.set_index('ENSG')
A=readcounts('data/GSE261239_Allergic_raw_gene_counts_GeneSymbols_GeneTypes.tsv.gz')
N=readcounts('data/GSE261239_Nonallergic_raw_gene_counts_GeneSymbols_GeneTypes.tsv.gz')
sym=A.GeneSymbol
countcols=[c for c in A.columns if c.startswith('SS')]
X=A[countcols].join(N[[c for c in N.columns if c.startswith('SS')]])
print('raw count matrix',X.shape,'library size med/min/max',X.sum().median(),X.sum().min(),X.sum().max())
# DESeq2-style median-ratio size factors on genes positive in all samples
pos=(X>0).all(axis=1)
loggeo=np.log(X[pos]).mean(axis=1)
sf=np.exp(np.log(X[pos]).sub(loggeo,axis=0).median())
print('size factor genes',int(pos.sum()),'size factors range',round(sf.min(),3),round(sf.max(),3))
C=X.div(sf,axis=1)
# pseudocount in normalized scale (0.5 / typical scale)
Y=np.log2(C+0.5)
# Build paired differences of allergen N2 vs saline N1
pairs=[]
for ind,g in samples.groupby('individual'):
 n1=g[g.visit=='N1'].iloc[0]; n2=g[g.visit=='N2'].iloc[0]
 assert n1.treatment=='Saline nasal spray' and n2.treatment=='Birch pollen extract'
 diff=Y[n2.sample_id]-Y[n1.sample_id]
 pairs.append(pd.Series(diff,name=ind))
D=pd.DataFrame(pairs)
meta=samples[samples.visit=='N2'].set_index('individual').loc[D.index]
print('paired differences matrix',D.shape,'groups',meta.group.value_counts().to_dict())
print('timepoints',meta.groupby(['group','time point']).size().to_string())
# omnibus paired t-test vs 0, plus group difference
for label,ids in [('allergic',meta.index[meta.group=='allergic']),('nonallergic',meta.index[meta.group=='nonallergic'])]:
 d=D.loc[ids]
 t,p=stats.ttest_1samp(d,0,axis=0)
 q=stats.false_discovery_control(np.nan_to_num(p,nan=1.0),method='bh') if hasattr(stats,'false_discovery_control') else None
 res=pd.DataFrame({'GeneSymbol':sym,'mean_log2_diff':d.mean(),'t':t,'p':p,'n':len(ids)},index=D.columns)
 res['q']=q if q is not None else np.nan
 res.to_csv(f'analysis/GSE261239_{label}_own_paired.tsv',sep='\t')
 print(label,'genes p<.01',int((res.p<.01).sum()),'q<.05',int((res.q<.05).sum()),'n tested',res.p.notna().sum())
# predefined histamine/mast-cell module (defined from histamine synthesis/receptors and IgE/mast-cell protease genes)
module=['HRH1','HRH2','HRH3','HRH4','HDC','HNMT','AOC1','MS4A2','FCER1A','FCER1G','KIT','CPA3','CMA1','TPSAB1','TPSB2','HPGDS','LTC4S','ALOX5','ALOX5AP','IL4','IL13','TNF','CCL17','CCL22','POSTN','CLCA1','MUC5AC']
ens=[e for e,s in sym.items() if s in module]
print('module genes detected',len(ens),'of',len(module))
for label,ids in [('allergic',meta.index[meta.group=='allergic']),('nonallergic',meta.index[meta.group=='nonallergic'])]:
 d=D.loc[ids]
 mod=d[ens].mean(axis=1)
 bg=d.dropna(axis=1)
 modmean=mod.mean(); t,p=stats.ttest_1samp(mod,0)
 # matched-expression permutation: sample genes within same mean-expression decile
 means=Y[meta.index.map(lambda x: None) if False else X.columns].mean(axis=1) if False else X.mean(axis=1)
 dec=pd.qcut(means,10,labels=False,duplicates='drop')
 rng=np.random.default_rng(42); null=[]
 poolmap={e:np.array(dec.index[(dec==dec.get(e,np.nan)) & ~dec.index.isin(ens)]) for e in ens}
 for _ in range(10000):
  chosen=[rng.choice(poolmap[e]) for e in ens if len(poolmap[e])]
  null.append(d[chosen].to_numpy().mean())
 print(label,'module mean paired log2 diff',round(modmean,3),'t',round(t,2),'p',p,'perm p',(np.array(null)>=modmean).mean())
 print(label,'module mean by time',mod.groupby(meta.loc[mod.index,'time point']).mean().round(3).to_dict())
# key genes table
key=['HRH1','HDC','HNMT','AOC1','FCER1A','MS4A2','CPA3','TPSAB1','POSTN','MUC5AC','IL13']
for label in ['allergic','nonallergic']:
 r=pd.read_csv(f'analysis/GSE261239_{label}_own_paired.tsv',sep='\t',index_col=0)
 print('\n',label,'key genes\n',r[r.GeneSymbol.isin(key)][['GeneSymbol','mean_log2_diff','t','p','q']].to_string())

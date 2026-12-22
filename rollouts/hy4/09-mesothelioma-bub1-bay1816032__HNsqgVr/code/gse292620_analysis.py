import gzip,re,json,numpy as np,pandas as pd
from scipy import stats
from statsmodels.formula.api import ols
from statsmodels.stats.multitest import multipletests
# GENCODE v39 gene_id -> symbol
mapping={}
with gzip.open('/app/data/gencode.v39.primary_assembly.annotation.gtf.gz','rt') as f:
 for line in f:
  if line.startswith('#'):continue
  gid=re.search(r'gene_id "([^"]+)"',line); name=re.search(r'gene_name "([^"]+)"',line)
  if gid and name: mapping[gid.group(1)]=name.group(1)
print('GTF gene IDs',len(mapping))
# featureCounts matrices
mats=[];labels=[]
for cell in ['H2052','H2452','H28']:
 fn=f'GSE292620_{cell}_counts.txt.gz'
 df=pd.read_csv(fn,sep='\t',skiprows=1)
 df=df.rename(columns={df.columns[0]:'gene_id'}).set_index('gene_id')
 cnt=df.iloc[:,5:]
 cnt=cnt.apply(pd.to_numeric,errors='coerce')
 bad=~np.isfinite(cnt.values).all(1)
 print(cell,'nonfinite rows dropped',int(bad.sum()))
 cnt=cnt.loc[~bad].astype(float)
 print(cell,'shape',cnt.shape,'columns',cnt.columns.tolist(),'total counts',cnt.sum().to_dict())
 mats.append(cnt); labels += [f'{cell}_{"KO" if "Ren" not in c else "Ren"}_{1 if "_1." in c else 2}' for c in cnt.columns]
X=pd.concat(mats,axis=1); X.columns=labels
assert X.index.is_unique and len(set(X.columns))==X.shape[1]
X=X.loc[~X.index.duplicated()]
sym=[mapping.get(g,g.split('.')[0]) for g in X.index]
print('combined',X.shape,'all-zero',int((X.sum(1)==0).sum()))
# DESeq2 median-of-ratios size factors
C=X.values.astype(float)
keep=(C>0).all(1);logC=np.log(C[keep]);loggeo=logC.mean(1);sf=np.exp(np.median(logC-loggeo[:,None],axis=0))
print('genes for size factors',keep.sum(),'size factors',dict(zip(labels,np.round(sf,3))))
N=C/sf
L=np.log2(N+1)
# metadata + pooled blocked OLS per gene
cond=np.array([1 if 'KO' in c else 0 for c in labels]); cell=np.array([c.split('_')[0] for c in labels])
D=np.column_stack([np.ones(len(labels)),cond,(cell=='H2452').astype(int),(cell=='H28').astype(int)])
print('finite L',np.isfinite(L).all(),'design rank',np.linalg.matrix_rank(D))
XtXinv=np.linalg.inv(D.T@D); beta=L@D@XtXinv
resid=L-beta@D.T; dof=L.shape[1]-D.shape[1]
sigma2=(resid**2).sum(1)/dof
se=np.sqrt(np.maximum(sigma2,1e-12)*XtXinv[1,1])
coefs=beta[:,1];tvals=np.divide(coefs,se,out=np.zeros_like(coefs),where=se>0);pvals=2*stats.t.sf(np.abs(tvals),dof)
q=multipletests(np.nan_to_num(pvals,nan=1),method='fdr_bh')[1]
expressed=(C.mean(1)>=10)
res=pd.DataFrame({'gene_id':X.index,'symbol':sym,'mean_count':C.mean(1),'log2FC':coefs,'t':tvals,'p':pvals,'q':q,'expressed':expressed})
res=res.set_index('symbol')
# collapse duplicate symbols by most expressed
res=res.sort_values('mean_count',ascending=False).loc[~res.index.duplicated()]
res.loc[res.p.isna(),'q']=np.nan
print('\nexpressed genes',expressed.sum(),'q<0.05',int((res.q<0.05).sum()))
print('top up/down:');print(res[res.q<0.05].sort_values('log2FC').head(15)[['log2FC','t','q']].to_string());print(res[res.q<0.05].sort_values('log2FC',ascending=False).head(15)[['log2FC','t','q']].to_string())
# prespecified gene sets
SAC=['BUB1','BUB1B','BUB3','MAD1L1','MAD2L1','MAD2L2','CDC20','TTK','AURKB','PLK1','SGO1','SGO2','CENPE','CENPF','KNL1','NDC80','MIS12','DSN1','NSL1','ZW10','ZWILCH','KNTC1','TRIP13','PTTG1','CDC27','ANAPC1','ANAPC4','ANAPC5','ANAPC7','CDC16','CDC23']
CYTOK=['CDKN1A','CCNA2','CCNB1','CCNB2','CDC20','PLK1','AURKB','PRC1','ANLN','RACGAP1','KIF23','ECT2','CEP55','BIRC5','TOP2A','MKI67']
for name,gs in [('SAC',SAC),('CYTOKINESIS_MITOSIS',CYTOK)]:
 gs=[g for g in gs if g in res.index and res.loc[g,'expressed']]
 ev=res[res.expressed & res.t.notna()]; el=ev.drop(gs)
 print('\n===',name,'n',len(gs),'present',gs)
 print(res.loc[gs,['mean_count','log2FC','t','q']].to_string())
 print('mean t set',ev.loc[gs,'t'].mean(),'background',el.t.mean(),'MW p (abs t)',stats.mannwhitneyu(abs(ev.loc[gs,'t']),abs(el.t),alternative='greater').pvalue)
 rng=np.random.default_rng(7);null=np.array([rng.choice(el.t.values,len(gs),replace=False).mean() for _ in range(10000)])
 print('mean t permutation p',((abs(null)>=abs(ev.loc[gs,'t'].mean())).sum()+1)/(len(null)+1),'mean |t| set',abs(ev.loc[gs,'t']).mean(),'background',abs(el.t).mean())
# per-line mean log2FC of normalized counts; BUB1 counts as perturbation check
print('\nPer-line BUB1 normalized counts')
bi=X.index.get_loc([g for g in X.index if mapping.get(g)=='BUB1'][0])
print(pd.DataFrame({'sample':labels,'BUB1_raw':C[bi],'size_factor':sf,'BUB1_norm':N[bi]}).to_string(index=False))
print('\nPer-line gene log2FC (KO mean / Ren mean)')
for g in ['BUB1','CDKN1A','CCNA2','CCNB1','CDC20','BUB3','BUB1B','MAD2L1','PLK1','AURKB']:
 if g not in res.index: continue
 j=res.index.get_loc(g); ix=X.index.get_loc(res.loc[g,'gene_id'])
 vals=[]
 for c in ['H2052','H2452','H28']:
  ko=np.mean([np.log2(N[ix,labels.index(s)]+1) for s in labels if s.startswith(c) and 'KO' in s])
  ren=np.mean([np.log2(N[ix,labels.index(s)]+1) for s in labels if s.startswith(c) and 'Ren' in s])
  vals.append(ko-ren)
 print(g,'per-line log2FC',np.round(vals,3),'pooled',round(res.loc[g,'log2FC'],3),'q',res.loc[g,'q'])
# output
res.to_csv('GSE292620_BUB1KO_DE.csv')
json.dump({'n_genes':int(X.shape[0]),'n_samples':len(labels),'labels':labels,'size_factors':dict(zip(labels,sf.tolist())),
 'n_expressed':int(expressed.sum()),'n_FDR05':int((res.q<0.05).sum()),
 'sets':{name:{'genes':[g for g in gs if g in res.index and res.loc[g,'expressed']],'mean_t':float(ev.loc[[g for g in gs if g in res.index and res.loc[g,'expressed']],'t'].mean()),'background_mean_t':float(el.t.mean()),'MW_abs_t_p':float(stats.mannwhitneyu(abs(ev.loc[[g for g in gs if g in res.index and res.loc[g,'expressed']],'t']),abs(el.t),alternative='greater').pvalue)} for name,gs in [('SAC',SAC),('CYTOKINESIS_MITOSIS',CYTOK)]},
 'selected':res.loc[[g for g in ['BUB1','CDKN1A','CCNA2','CCNB1','CDC20','BUB3','BUB1B','MAD2L1','PLK1','AURKB'] if g in res.index],['mean_count','log2FC','t','p','q']].to_dict('index')},open('GSE292620_results.json','w'),indent=2)

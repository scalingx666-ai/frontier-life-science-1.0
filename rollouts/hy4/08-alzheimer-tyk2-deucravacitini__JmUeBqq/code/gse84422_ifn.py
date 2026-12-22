import numpy as np,pandas as pd,csv,re,statsmodels.formula.api as smf,scipy.stats as st,patsy
from statsmodels.stats.multitest import multipletests
rng=np.random.default_rng(1900)
SOFT='/app/analysis/logs/GSE84422_family_head.soft'; MAT='/app/analysis/logs/GSE84422_GPL570_matrix.txt'
# platform probe annotation (first platform table in partial SOFT = GPL570)
lines=open(SOFT).read().splitlines(); a=lines.index('!platform_table_begin'); b=lines.index('!platform_table_end')
hdr=lines[a+1].split('\t'); symcol=hdr.index('Gene Symbol')
probe2genes={}
for l in lines[a+2:b]:
 p=l.split('\t'); sym=p[symcol] if len(p)>symcol else ''
 probe2genes[p[0]]=set(x.strip().upper() for x in sym.split('///') if x.strip())
print('probes annotated',len(probe2genes))
# human homologs from AEC-derived signature + core pathway genes
sig=pd.read_csv('/app/analysis/tables/tyk2_dependent_IFN_signature.csv')
syms=set(x.upper() for x in sig.symbol.dropna())|{'TYK2','IFNAR1','IFNAR2','JAK1','STAT1','STAT2','IRF9','ISG15','MX1','OAS1','OAS2','OAS3','IFIT1','IFIT2','IFIT3','IFITM3','GBP1','GBP2','USP18','RSAD2','IFI44','IFI44L','IRF7','BST2','CMPK2','XAF1','DDX60','HERC6','ZBP1','DDX58','IFITM1'}
sel=sorted(p for p,g in probe2genes.items() if g & syms)
print('selected probes',len(sel),'genes covered',len(set().union(*[probe2genes[p]&syms for p in sel])))
# parse sample metadata
meta={}; fields=['Sample_title','Sample_geo_accession','Sample_characteristics_ch1']
with open(MAT) as f:
 for l in f:
  if l.startswith('!series_matrix_table_begin'):break
  if any(l.startswith('!'+x+'\t') for x in fields):
   row=next(csv.reader([l.rstrip('\n')],delimiter='\t',quotechar='"'))
   key=row[0].lstrip('!'); meta.setdefault(key,[]).append(row[1:])
for k,v in meta.items():print('meta',k,'rows',len(v),'ncols',len(v[0]))
samples=meta['Sample_geo_accession'][0]
md=pd.DataFrame({'gsm':samples,'title':meta['Sample_title'][0]})
for row in meta['Sample_characteristics_ch1']:
 k=row[0].split(': ',1)[0]; md[k]=[x.split(': ',1)[1] if ': ' in x else x for x in row]
md['subject']=md.title.str.extract(r'Subject (\d+)')[0]; md['region']=md.title.str.extract(r'region (.+)')[0]
md['AD']=(md['neuropathological category']!='Normal').astype(int)
for c in ['age','postmortem interval minutes','ph','braak neurofibrillary tangle score','average neuritic plaque density','sum of cerad rating scores in multiple brain regions','sum of neurofibrillary tangles density in multiple brain regions']:
 md[c]=pd.to_numeric(md[c],errors='coerce')
print('samples',len(md),'AD',md.AD.value_counts().to_dict(),'subjects',md.subject.nunique(),'regions',md.region.nunique())
# parse only selected expression rows
vals={}; header=None
with open(MAT) as f:
 for l in f:
  if l.startswith('!series_matrix_table_begin'):
   header=[x.strip('"') for x in next(f).rstrip('\n').split('\t')]; break
 for l in f:
  if l.startswith('!series_matrix_table_end'):break
  p=l.rstrip('\n').split('\t'); p[0]=p[0].strip('"')
  if p[0] in sel:vals[p[0]]=np.array([float(x) if x not in ('','NA','null') else np.nan for x in p[1:]])
E=pd.DataFrame.from_dict(vals,orient='index',columns=header[1:]); print('expression',E.shape,'range',np.nanmin(E.values),np.nanmax(E.values),'mean',np.nanmean(E.values))
print('sample order match',list(E.columns)==list(md.gsm))
# gene-level average of probes, then z across samples; mapping one probe to multiple genes
rows={}
for p in E.index:
 for g in probe2genes[p]&syms:rows.setdefault(g,[]).append(E.loc[p].to_numpy())
G=pd.DataFrame({g:np.nanmean(v,axis=0) for g,v in rows.items()},index=E.columns)
print('genes',G.shape,'examples',G.columns[:15].tolist())
Z=(G-G.mean())/G.std(); md=md.set_index('gsm').loc[Z.index]
# signature restricted to human homologs of empirical mouse signature
human_sig=sorted(set(x.upper() for x in sig.symbol.dropna())&set(G.columns))
print('empirical-signature human homologs on array',len(human_sig),human_sig)
core=sorted((syms&set(G.columns))-{'TYK2','JAK1','IFNAR1','IFNAR2','IFNAR2','STAT1','STAT2','IRF9'})
print('all IFN genes',len(core),core)
# expression range check; likely log2 scale
print('gene means',G[human_sig].mean().sort_values(ascending=False).head(10).round(2).to_dict())
def fit_score(genes):
 d=md.copy(); d['y']=Z[genes].mean(axis=1).to_numpy()
 fo='y ~ AD + age + C(Sex) + C(race) + postmortem_interval_minutes + ph + C(region)'
 f=smf.ols(fo,data=d).fit(cov_type='cluster',cov_kwds={'groups':d.subject})
 return f,f.params['AD'],f.bse['AD'],f.pvalues['AD']
# rename columns for formula
md=md.rename(columns={'postmortem interval minutes':'postmortem_interval_minutes','Sex':'Sex','race':'race'})
for name,genes in [('empirical',human_sig),('core',core)]:
 f,beta,se,p=fit_score(genes);print('score',name,'n genes',len(genes),'n samples',int(f.nobs),'beta',beta,'se',se,'p',p,'R2',f.rsquared)
# TYK2 and other single genes, BH
res=[]
for g in sorted(syms&set(G.columns)):
 d=md.copy();d['y']=Z[g].to_numpy();f=smf.ols('y ~ AD + age + C(Sex) + C(race) + postmortem_interval_minutes + ph + C(region)',data=d).fit(cov_type='cluster',cov_kwds={'groups':d.subject});res.append((g,f.params['AD'],f.pvalues['AD']))
R=pd.DataFrame(res,columns=['gene','beta','p']);R['q']=multipletests(R.p,method='fdr_bh')[1];R.to_csv('/app/analysis/tables/gse84422_IFN_gene_tests.csv',index=False)
print('single gene FDR<0.05',sum(R.q<0.05),'top\n',R.sort_values('p').head(15).to_string(index=False))
# random set permutation, expression-matched by deciles
mean_expr=G.mean();dec=pd.Series(np.digitize(mean_expr,np.quantile(mean_expr,np.linspace(0,1,11)[1:-1])),index=G.columns)
pools=[list(dec[dec==d].index) for d in dec[human_sig]]
d=md.copy();X=patsy.dmatrix('AD + age + C(Sex) + C(race) + postmortem_interval_minutes + ph + C(region)',d,return_type='dataframe').to_numpy();j=list(patsy.dmatrix('AD + age + C(Sex) + C(race) + postmortem_interval_minutes + ph + C(region)',d,return_type='dataframe').design_info.column_names).index('AD')
def tstat(X,y):
 beta,_,rank,_=np.linalg.lstsq(X,y,rcond=None);r=y-X@beta;s2=r@r/(len(y)-rank);return beta[j]/np.sqrt((s2*np.linalg.pinv(X.T@X))[j,j])
obs=tstat(X,Z[human_sig].mean(axis=1).to_numpy());tr=[]
for k in range(2000):
 gs=[rng.choice(p) for p in pools];tr.append(tstat(X,Z[gs].mean(axis=1).to_numpy()))
tr=np.array(tr);print('random expression-matched sets observed t',obs,'empirical 2-sided p',(abs(tr)>=abs(obs)).mean())

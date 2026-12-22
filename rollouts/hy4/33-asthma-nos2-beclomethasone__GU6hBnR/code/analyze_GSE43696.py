import gzip,pandas as pd,numpy as np,json,re
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold,RepeatedStratifiedKFold,cross_val_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score
fn='/app/data/GSE43696_series_matrix.txt.gz'
lines=gzip.open(fn,'rt',errors='replace').read().splitlines()
meta={}; samples=None
for line in lines:
 if line.startswith('!Sample_geo_accession'):
  samples=[x.strip('"') for x in line.split('\t')[1:]]
 elif line.startswith('!Sample_') and samples is not None:
  k=line.split('\t')[0][1:]; vals=[x.strip('"') for x in line.split('\t')[1:]]
  meta.setdefault(k,[]).append(vals)
 elif line.startswith('!series_matrix_table_begin'):
  st=lines.index(line); break
en=lines.index('!series_matrix_table_end')
from io import StringIO
X=pd.read_csv(StringIO('\n'.join(lines[st+1:en])),sep='\t',index_col=0).apply(pd.to_numeric,errors='coerce')
X.columns=[c.strip('"') for c in X.columns]
print('expression matrix',X.shape,'samples',len(samples),'missing cells',X.isna().sum().sum())
md=pd.DataFrame({'sample':samples})
for k,v in meta.items():
 if k in ['Sample_characteristics_ch1']:
  for j,vals in enumerate(v): md['char'+str(j)]=vals
 elif len(v)==1: md[k]=v[0]
chars=md[[c for c in md if c.startswith('char')]].apply(lambda r: {x.split(':',1)[0].strip().lower():x.split(':',1)[1].strip() for x in r if ':' in x},axis=1)
for key in ['disease state','gender','age']:
 md[key]=[d.get(key,np.nan) for d in chars]
md['age']=pd.to_numeric(md.age,errors='coerce')
md['group']=md['disease state'].map({'Control':'control','Mild/Moderate Asthma':'moderate','Moderate Asthma':'moderate','Severe Asthma':'severe','Mild-Moderate Asthma':'moderate'})
print('groups',md.group.value_counts(dropna=False).to_dict())
print('age/sex by group\n',md.groupby('group').agg(n=('sample','size'),age=('age','mean'),female=('gender',lambda x:(x=='female').mean())).to_string())
A=pd.read_csv('/app/data/GPL6480.annot.gz',sep='\t',skiprows=28,comment='!',low_memory=False)
sym=A.set_index('ID')['Gene symbol'].astype(str)
sym=sym[sym!='']
print('annotation probes',len(sym),'unique symbols',sym.nunique())
def probe(g):
 ids=sym[sym==g].index.tolist(); ids=[x for x in ids if x in X.index]
 return ids
def expr(g):
 ids=probe(g)
 if not ids: return pd.Series(np.nan,index=X.columns)
 z=(X.loc[ids].sub(X.loc[ids].mean(1),axis=0)).div(X.loc[ids].std(1).replace(0,np.nan),axis=0)
 return z.mean(0)
genes=['NOS2','NOS1','NOS3','POSTN','CLCA1','SERPINB2','IL13','IL4','IL5','CCL26','DUOX2','TPO','PTPRC','EPCAM','KRT8','SCGB1A1','FOXJ1','MUC5AC','IL6','CXCL8','TSC22D3','FKBP5','NR3C1']
E=pd.DataFrame({g:expr(g) for g in genes})
E['raw_NOS2']=X.loc[probe('NOS2')[0]]
E=E.join(md.set_index('sample')).reset_index().rename(columns={'index':'sample'})
print('\nprobe map',{g:probe(g) for g in genes})
print('\nNOS2 descriptive by group\n',E.groupby('group').raw_NOS2.agg(['count','mean','median','std']).to_string())
def contrast(a,b,col='raw_NOS2',groupcol='group'):
 x=E.loc[E[groupcol]==a,col].dropna(); y=E.loc[E[groupcol]==b,col].dropna()
 t=stats.ttest_ind(x,y,equal_var=False); u=stats.mannwhitneyu(x,y,alternative='two-sided')
 d=(x.mean()-y.mean())/np.sqrt((x.var(ddof=1)+y.var(ddof=1))/2)
 rb=2*u.statistic/(len(x)*len(y))-1
 return {'a':a,'b':b,'n_a':len(x),'n_b':len(y),'mean_diff':x.mean()-y.mean(),'cohen_d':d,'welch_t':t.statistic,'welch_p':t.pvalue,'MWU_p':u.pvalue,'rank_biserial':rb}
E['group2']=np.where(E.group=='control','control','asthma')
cs=[contrast('severe','control'),contrast('moderate','control'),contrast('severe','moderate'),contrast('asthma','control',groupcol='group2')]
print('\nNOS2 contrasts')
for c in cs: print(c)
# Transcriptome-wide Welch tests and BH FDR, severe vs control
Y=X[E.loc[E.group.isin(['severe','control']),'sample']]
g_=E.set_index('sample').loc[Y.columns,'group']
a=Y.loc[:,g_=='severe'].to_numpy(); b=Y.loc[:,g_=='control'].to_numpy()
av=a.mean(1); bv=b.mean(1); va=a.var(1,ddof=1); vb=b.var(1,ddof=1)
tt=(av-bv)/np.sqrt(va/len(g_[g_=='severe'])+vb/len(g_[g_=='control']))
df=(va/len(g_[g_=='severe'])+vb/len(g_[g_=='control']))**2/((va/len(g_[g_=='severe']))**2/(len(g_[g_=='severe'])-1)+(vb/len(g_[g_=='control']))**2/(len(g_[g_=='control'])-1))
p=2*stats.t.sf(np.abs(tt),df); q=multipletests(p,method='fdr_bh')[1]
res=pd.DataFrame({'probe':X.index,'mean_diff':av-bv,'t':tt,'p':p,'q':q}).set_index('probe')
nos=probe('NOS2')[0]
print('\ntranscriptome-wide severe-control: p<0.05',int((p<0.05).sum()),'q<0.05',int((q<0.05).sum()),'NOS2',res.loc[nos].to_dict(),'rank_p',int((p<res.loc[nos,'p']).sum()+1))
# Adjusted models
d=E.dropna(subset=['raw_NOS2','age','gender','group']).copy()
d['female']=(d.gender=='female').astype(int); d['severe']=(d.group=='severe').astype(int); d['moderate']=(d.group=='moderate').astype(int)
d['PTPRC_z']=d.PTPRC; d['EPCAM_z']=d.EPCAM
for formula in ['raw_NOS2 ~ severe + moderate + age + female','raw_NOS2 ~ severe + moderate + age + female + PTPRC_z + EPCAM_z']:
 f=smf.ols(formula,data=d).fit()
 print('\nOLS',formula,'n',int(f.nobs),'R2',f.rsquared)
 print(f.params[['severe','moderate']].to_dict(),'p',f.pvalues[['severe','moderate']].to_dict(),'CI',f.conf_int().loc[['severe','moderate']].values.tolist())
# permutation test
rng=np.random.default_rng(20261220); x=d.loc[d.group=='severe','raw_NOS2'].to_numpy(); y=d.loc[d.group=='control','raw_NOS2'].to_numpy(); obs=x.mean()-y.mean(); pool=np.r_[x,y]; nx=len(x)
perm=np.array([(lambda z:z[:nx].mean()-z[nx:].mean())(rng.permutation(pool)) for _ in range(10000)])
print('\npermutation severe-control observed diff',obs,'two-sided p',(1+np.sum(np.abs(perm)>=abs(obs)))/10001)
# Coexpression
E['Th2_z']=E[['POSTN','CLCA1','SERPINB2']].apply(lambda c:(c-c.mean())/c.std()).mean(1)
cols=['Th2_z','POSTN','CLCA1','SERPINB2','DUOX2','TPO','PTPRC','EPCAM','IL6','CXCL8']
print('\nSpearman NOS2 correlations')
for c in cols:
 r,pv=stats.spearmanr(E.raw_NOS2,E[c],nan_policy='omit'); print(c,r,pv)
d['Th2_z']=E.loc[d.index,'Th2_z']
resid=smf.ols('raw_NOS2 ~ C(group) + age + female + PTPRC_z + EPCAM_z',data=d).fit().resid
th2=smf.ols('Th2_z ~ C(group) + age + female + PTPRC_z + EPCAM_z',data=d).fit().resid
print('partial residual Spearman NOS2 ~ Th2_z after group, age, sex, PTPRC, EPCAM',stats.spearmanr(resid,th2))
# Prediction AUC by CV
pred={}
for label,mask in [('severe_vs_control',E.group.isin(['severe','control'])),('asthma_vs_control',E.group.notna())]:
 dd=E.loc[mask].dropna(subset=['raw_NOS2','group2'])
 yy=(dd.group=='severe').astype(int) if label=='severe_vs_control' else (dd.group2=='asthma').astype(int)
 scores=cross_val_score(make_pipeline(StandardScaler(),LogisticRegression(max_iter=1000)),dd[['raw_NOS2']],yy,cv=RepeatedStratifiedKFold(n_splits=5,n_repeats=20,random_state=42),scoring='roc_auc')
 pred[label]={'n':int(len(dd)),'cases':int(yy.sum()),'auc_mean':float(scores.mean()),'auc_sd':float(scores.std()),'auc_min':float(scores.min()),'auc_max':float(scores.max())}
 print('\nCV prediction',label,pred[label])
E.to_csv('GSE43696_processed.csv',index=False)
res.to_csv('GSE43696_severe_control_allprobes.csv')
json.dump({'shape':X.shape,'groups':md.group.value_counts().to_dict(),'contrasts':cs,'NOS2_fdr':float(res.loc[nos,'q']),'NOS2_p':float(res.loc[nos,'p']),'n_q05':int((q<0.05).sum()),'prediction':pred},open('GSE43696_summary.json','w'),indent=1,default=float)

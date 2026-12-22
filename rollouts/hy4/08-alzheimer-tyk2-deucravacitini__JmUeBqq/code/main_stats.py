import numpy as np,pandas as pd,scipy.stats as st,statsmodels.api as sm,statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
import csv,os,re,json
rng=np.random.default_rng(20261219)
OUT='/app/analysis/tables'
def bh(p): return multipletests(p,method='fdr_bh')[1]
def formula_ols(df,y,formula,term,cov='HC3'):
 fit=smf.ols(formula,data=df).fit(cov_type=cov)
 return dict(beta=fit.params[term],se=fit.bse[term],t=fit.tvalues[term],p=fit.pvalues[term],r2=fit.rsquared,n=int(fit.nobs),fit=fit)
def tstat_design(X,y,idx):
 beta,_,rank,_=np.linalg.lstsq(X,y,rcond=None); r=y-X@beta; dof=len(y)-rank
 s2=r@r/dof; cov=s2*np.linalg.pinv(X.T@X); return beta[idx]/np.sqrt(cov[idx,idx])
def design_from_df(df,formula,term,subset=None):
 d=df if subset is None else df.loc[subset]
 y=np.zeros(len(d)); X=sm.add_constant(patsy.dmatrix(formula.split('~')[1].split('+'),d,return_type='dataframe')) if False else None
 return d
import patsy

# ---------------- Human Xenium LATE-NC ----------------
print('========== HUMAN XENIUM GSE352490 ==========')
don=pd.read_csv(OUT+'/gse352490_donors.csv')
z=np.load(OUT+'/gse352490_pseudobulk.npz'); features=z['features']; pb=z['pseudobulk'].astype(float)
panel=list(csv.DictReader(open('/app/analysis/logs/GSE352490_panel.csv')))
ordinary=np.array([i for i,f in enumerate(features) if any(r['feature']==f and r['feature_type']=='Gene Expression' and r['probe_class']=='ordinary' for r in panel)])
feature_to_idx={f:i for i,f in enumerate(features)}
cpm=pb/pb.sum(axis=1,keepdims=True)*1e6
log=np.log2(cpm+1)
don['age_fill']=don.age.fillna(don.age.median())
don['is_late']=don.late_pos.astype(int)
# cell composition from per-cell metadata
fractions=np.zeros((len(don),8)); types=['Astro','CSF','ExcN','InhN','Micro/Macro/T','OPC','Oligo','Vascular']
for i,row in don.iterrows():
 p=f"/app/data/raw/GSE352490/{row.gsm}_{row.donor.replace('-','_')}_cell_metadata.csv.gz"
 md=pd.read_csv(p); qc=md.qc_pass.fillna(False).astype(bool); rel=md.celltype_depth_ok_nCount_ge6.fillna(False).astype(bool)
 ct=md.celltype.fillna('').astype(str)
 for j,t in enumerate(types): fractions[i,j]=((qc&rel)&(ct==t)).sum()/qc.sum()
for j,t in enumerate(types): don['frac_'+t.replace('/','_')]=fractions[:,j]
# formula with paired slide-block fixed effects and demographics
f_h='y ~ is_late + age_fill + C(sex) + C(block)'
def human_fit(y):
 d=don.copy(); d['y']=y; return formula_ols(d,'y',f_h,'is_late')
# positive control: TDP-43 pathology cryptic exon
cryptic=log[:,feature_to_idx['CE_STMN2']]
print('CE_STMN2 log2CPM means LATE0/LATE2-3',cryptic[~don.late_pos].mean(),cryptic[don.late_pos].mean(),'MannWhitney p',st.mannwhitneyu(cryptic[don.late_pos],cryptic[~don.late_pos],alternative='greater').pvalue,'OLS',human_fit(cryptic))
# panel-accessible IFN genes
ifn=['IFITM3','OAS3','STAT3','B2M','TBK1','TRAF3']
for g in ifn:
 y=log[:,feature_to_idx[g]]; r=human_fit(y)
 print('gene',g,'mean0',round(y[~don.late_pos].mean(),3),'mean+',round(y[don.late_pos].mean(),3),'beta',round(r['beta'],3),'p',r['p'],'MW p greater',st.mannwhitneyu(y[don.late_pos],y[~don.late_pos],alternative='greater').pvalue)
# gene-wide tests on ordinary genes
res=[]
for i in ordinary:
 r=human_fit(log[:,i]); res.append((features[i],r['beta'],r['p'],log[:,i].mean()))
gw=pd.DataFrame(res,columns=['gene','beta','p','mean_log2cpm']); gw['q']=bh(gw.p); gw.to_csv(OUT+'/gse352490_gene_tests.csv',index=False)
print('gene-wide n',len(gw),'FDR<0.05',sum(gw.q<0.05),'top10\n',gw.sort_values('p').head(10).to_string(index=False))
# score: mean z of logCPM across donors, and expression-matched permutation
Z=(log-log.mean(axis=0))/(log.std(axis=0)+1e-9)
def score_from_indices(ix):return Z[:,ix].mean(axis=1)
sig_idx=np.array([feature_to_idx[g] for g in ifn]); obs=score_from_indices(sig_idx); r=human_fit(obs)
print('panel IFN 6-gene score OLS beta',r['beta'],'p',r['p'],'t',r['t'],'means',obs[~don.late_pos].mean(),obs[don.late_pos].mean())
# random sets matched to expression deciles
mean_expr=log[:,ordinary].mean(axis=0); dec=np.digitize(mean_expr,np.quantile(mean_expr,np.linspace(0,1,11)[1:-1]))
target_dec=np.array([dec[np.where(ordinary==i)[0][0]] for i in sig_idx]); pools=[np.where(dec==d)[0] for d in target_dec]
d=don.copy(); X=patsy.dmatrix('is_late + age_fill + C(sex) + C(block)',d,return_type='dataframe').to_numpy(); j=list(patsy.dmatrix('is_late + age_fill + C(sex) + C(block)',d,return_type='dataframe').design_info.column_names).index('is_late')
tobs=tstat_design(X,obs,j); trand=[]
for k in range(10000):
 ix=ordinary[np.array([rng.choice(pool) for pool in pools])]; trand.append(tstat_design(X,score_from_indices(ix),j))
trand=np.array(trand); print('random 6-gene sets: observed t',tobs,'empirical two-sided p',(np.abs(trand)>=abs(tobs)).mean(),'q95 |t|',np.quantile(abs(trand),.95))
# cell-type-stratified score
cz=np.load(OUT+'/gse352490_celltype_pseudobulk.npz'); ctres=[]
for typ in types:
 key=typ.replace('/','_') if typ.replace('/','_') in cz.files else typ
 if key not in cz.files: continue
 M=cz[key].astype(float); L= np.log2(M/M.sum(axis=1,keepdims=True)*1e6+1); Zc=(L-L.mean(axis=0))/(L.std(axis=0)+1e-9)
 sc=Zc[:,sig_idx].mean(axis=1); rr=human_fit(sc)
 ctres.append(dict(celltype=typ,beta=rr['beta'],p=rr['p'],mean0=sc[~don.late_pos].mean(),meanlate=sc[don.late_pos].mean(),total_counts=M.sum()))
ctres=pd.DataFrame(ctres); ctres['q']=bh(ctres.p); ctres.to_csv(OUT+'/gse352490_celltype_IFN_score.csv',index=False)
print('cell-type score results\n',ctres.to_string(index=False))
# control for microglia fraction
d=don.copy(); d['y']=obs; f2='y ~ is_late + age_fill + C(sex) + C(block) + frac_Micro_Macro_T'
r2=formula_ols(d,'y',f2,'is_late'); print('score adjusted additionally for microglia fraction beta',r2['beta'],'p',r2['p'])

# ---------------- Mouse ADRD GSE293440 ----------------
print('\n========== MOUSE ADRD GSE293440 ==========')
soft=open('/app/analysis/logs/GSE293440_family.soft').read().splitlines()
samples=[]; cur=None
for l in soft:
 if l.startswith('^SAMPLE'):cur={}; samples.append(cur)
 elif cur is not None:
  if l.startswith('!Sample_title'):cur['title']=l.split(' = ',1)[1]
  elif l.startswith('!Sample_description'):cur['library']=l.split(' = ',1)[1].replace('Library name: ','').strip()
  elif l.startswith('!Sample_characteristics'):
   k,v=l.split(' = ',1)[1].split(': ',1); cur[k]=v
ms=pd.DataFrame(samples); parts=ms.title.str.split(',',expand=True)
ms['sex']=parts[0].str.strip(); ms['age']=pd.to_numeric(ms['age']); ms['strain']=parts[2].str.strip(); ms['genotype']=parts[3].str.strip()
ms['tardbp']=ms.genotype.str.contains('Tardbp').astype(int)
ms['ad_ki']=ms.genotype.str.startswith('APP-PSEN1').astype(int)
ms=ms.set_index('library')
fp=pd.read_csv('/app/data/raw/GSE293440_fpkm.csv.gz',index_col=0,usecols=range(291)).astype('float32')
print('FPKM shape',fp.shape,'metadata',ms.shape,'columns matched',sum(c in ms.index for c in fp.columns))
ms=ms.loc[fp.columns]; F=np.log2(fp.to_numpy()+1); genes=fp.index.to_numpy(); gidx={g:i for i,g in enumerate(genes)}
print('genotype counts\n',ms.genotype.value_counts().to_string())
# load signatures
sig=pd.read_csv(OUT+'/tyk2_dependent_IFN_signature.csv',index_col=0)
ctl=pd.read_csv(OUT+'/IFNL_preserved_shared_ISG_signature.csv',index_col=0)
sigix=np.array([gidx[g] for g in sig.index if g in gidx]); ctlix=np.array([gidx[g] for g in ctl.index if g in gidx])
FZ=(F-F.mean(axis=1,keepdims=True))/(F.std(axis=1,keepdims=True)+1e-9)
def mscore(ix):return FZ[ix,:].mean(axis=0)
ms['score']=mscore(sigix); ms['shared_ISG']=mscore(ctlix)
# find Tyk2 gene id
sym={}
for l in open(OUT+'/ensembl_mouse_gene_symbols.tsv'):
 parts=l.rstrip('\n').split('\t'); sym[parts[0]]=parts[1] if len(parts)>1 else ''
tyk2=[g for g in genes if sym.get(g,'')=='Tyk2']; print('Tyk2 Ensembl IDs',tyk2,'FPKM means',[2**F[gidx[g],:].mean()-1 for g in tyk2])
if tyk2: ms['Tyk2_log2']=F[gidx[tyk2[0]],:]
# matched-pair primary model
pair=ms[ms.genotype.isin(['APP-PSEN1-Mapt','APP-PSEN1-Mapt-Tardbp'])].copy()
formula_m='score ~ tardbp + age + C(sex) + C(strain)'
r=formula_ols(pair,'score',formula_m,'tardbp'); print('matched pair n',len(pair),'groups',pair.genotype.value_counts().to_dict(),'score means',pair.groupby('genotype').score.mean().round(3).to_dict())
print('TYK2-dependent 50-ISG score OLS beta',r['beta'],'se',r['se'],'p',r['p'])
print('shared ISG score',formula_ols(pair,'shared_ISG','shared_ISG ~ tardbp + age + C(sex) + C(strain)','tardbp'))
print('Tyk2 mRNA',formula_ols(pair,'Tyk2_log2','Tyk2_log2 ~ tardbp + age + C(sex) + C(strain)','tardbp'))
# broader AD knock-in model with base genotype fixed effects
broad=ms[ms.ad_ki==1].copy(); broad['base']=broad.genotype.str.replace('-Tardbp','',regex=False)
r=formula_ols(broad,'score','score ~ tardbp + C(base) + age + C(sex) + C(strain)','tardbp'); print('broad AD-KI n',len(broad),'beta',r['beta'],'p',r['p'],'base groups',broad.base.value_counts().to_dict())
# permutation matched to expression decile, same matched-pair design
X=patsy.dmatrix('tardbp + age + C(sex) + C(strain)',pair,return_type='dataframe').to_numpy(); cols=patsy.dmatrix('tardbp + age + C(sex) + C(strain)',pair,return_type='dataframe').design_info.column_names; j=cols.index('tardbp')
expr=F[:,pair.index.map({c:i for i,c in enumerate(fp.columns)}).to_numpy()].mean(axis=1) if False else F.mean(axis=1)
expressed=np.where(expr>1)[0]; edec=np.digitize(expr,np.quantile(expr[expressed],np.linspace(0,1,11)[1:-1]))
tdec=edec[sigix]; pools=[np.where((edec==d)&(expr>1))[0] for d in tdec]
tobs=tstat_design(X,pair.score.to_numpy(),j); trand=[]
for k in range(5000):
 ix=np.array([rng.choice(p) for p in pools]); trand.append(tstat_design(X,FZ[ix,:].mean(axis=0)[pair.index.map({c:i for i,c in enumerate(fp.columns)}).to_numpy()],j))
trand=np.array(trand); print('mouse random 50-gene sets observed t',tobs,'empirical two-sided p',(np.abs(trand)>=abs(tobs)).mean(),'q95 |t|',np.quantile(abs(trand),.95))
# gene-level signature effects with BH
rows=[]
for g in sig.index:
 ix=gidx[g]; y=F[ix,pair.index.map({c:i for i,c in enumerate(fp.columns)}).to_numpy()]
 rr=formula_ols(pair.assign(y=y),'y','y ~ tardbp + age + C(sex) + C(strain)','tardbp')
 rows.append((g,sig.loc[g,'symbol'],rr['beta'],rr['p']))
gt=pd.DataFrame(rows,columns=['gene','symbol','beta','p']); gt['q']=bh(gt.p); gt.to_csv(OUT+'/gse293440_signature_gene_tests.csv',index=False)
print('signature genes up beta>0',sum(gt.beta>0),'nominal p<.05',sum((gt.beta>0)&(gt.p<.05)),'FDR<.05',sum((gt.beta>0)&(gt.q<.05)))
print('top signature genes\n',gt.sort_values('p').head(10).to_string(index=False))

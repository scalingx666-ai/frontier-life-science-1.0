import gzip, json, re
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
from io import StringIO

fn='/app/data/GSE4302_fixed.gz'
lines=gzip.open(fn,'rt',errors='replace').read().splitlines()
meta={}; samples=None
samples=[x.strip('"') for x in next(l for l in lines if l.startswith('!Sample_geo_accession')).split('\t')[1:]]
for line in lines:
    if line.startswith('!Sample_'):
        k=line.split('\t')[0][1:]; vals=[x.strip('"') for x in line.split('\t')[1:]]
        meta.setdefault(k,[]).append(vals)
    elif line.startswith('!series_matrix_table_begin'):
        st=lines.index(line); break
en=lines.index('!series_matrix_table_end')
X=pd.read_csv(StringIO('\n'.join(lines[st+1:en])),sep='\t',index_col=0).apply(pd.to_numeric,errors='coerce')
X.columns=[c.strip('"') for c in X.columns]
md=pd.DataFrame({'sample':samples})
for k,v in meta.items():
    if len(v)==1: md[k]=v[0]
md['title']=md.Sample_title
md['group']=md.Sample_characteristics_ch1.str.replace('sample type: ','',regex=False).map({
    'Asthmatic at baseline':'asthma_baseline','Healthy control':'healthy','Smoker':'smoker',
    'Asthmatic after Flovent':'flovent','Asthmatic after Placebo':'placebo'})
print('matrix',X.shape,'samples',len(samples),'missing',int(X.isna().sum().sum()),'range',float(X.min().min()),float(X.max().max()))
print('groups',md.group.value_counts().to_dict())
A=pd.read_csv('/app/data/GPL570.annot.gz',sep='\t',skiprows=26,comment='!',low_memory=False)
sym=A.set_index('ID')['Gene symbol'].astype(str)
sym=sym[sym!='']
print('annotation rows',len(sym),'unique symbols',sym.nunique())
def probe(g):
    ids=sym[sym.apply(lambda s: g in s.split('///'))].index.tolist()
    return [x for x in ids if x in X.index]
def expr(g):
    ids=probe(g)
    if not ids: return pd.Series(np.nan,index=X.columns)
    z=(X.loc[ids].sub(X.loc[ids].mean(1),axis=0)).div(X.loc[ids].std(1).replace(0,np.nan),axis=0)
    return z.mean(0)
genes=['NOS2','NOS1','NOS3','POSTN','CLCA1','SERPINB2','IL13','IL4','IL5','CCL26','FKBP5','TSC22D3','NR3C1','PTPRC','EPCAM','MUC5AC']
E=pd.DataFrame({g:expr(g) for g in genes})
nosprobes=probe('NOS2')
E['raw_NOS2']=X.loc[nosprobes[0]]
E=E.join(md.set_index('sample')[['title','group']]).reset_index().rename(columns={'index':'sample'})
print('probes',{g:probe(g) for g in genes})
print('\nNOS2 by group (log2 RMA units)')
print(E.groupby('group').raw_NOS2.agg(['count','mean','median','std']).to_string())
def contrast(a,b,col='raw_NOS2'):
    x=E.loc[E.group==a,col].dropna(); y=E.loc[E.group==b,col].dropna()
    t=stats.ttest_ind(x,y,equal_var=False); u=stats.mannwhitneyu(x,y,alternative='two-sided')
    d=(x.mean()-y.mean())/np.sqrt((x.var(ddof=1)+y.var(ddof=1))/2)
    return {'a':a,'b':b,'n_a':len(x),'n_b':len(y),'mean_diff':x.mean()-y.mean(),'cohen_d':d,
            'welch_t':t.statistic,'welch_p':t.pvalue,'MWU_p':u.pvalue}
cs=[contrast('asthma_baseline','healthy'),contrast('smoker','healthy'),contrast('asthma_baseline','smoker')]
for c in cs: print('contrast',c)
# transcriptome-wide baseline asthma vs healthy
cols=E.loc[E.group.isin(['asthma_baseline','healthy']),'sample']
Y=X[cols]; g_=E.set_index('sample').loc[cols,'group']
a=Y.loc[:,g_=='asthma_baseline'].to_numpy(); b=Y.loc[:,g_=='healthy'].to_numpy()
av,bv=a.mean(1),b.mean(1); va,vb=a.var(1,ddof=1),b.var(1,ddof=1)
na,nb=a.shape[1],b.shape[1]
tt=(av-bv)/np.sqrt(va/na+vb/nb)
df=(va/na+vb/nb)**2/((va/na)**2/(na-1)+(vb/nb)**2/(nb-1))
p=2*stats.t.sf(np.abs(tt),df); q=multipletests(p,method='fdr_bh')[1]
res=pd.DataFrame({'probe':X.index,'mean_diff':av-bv,'t':tt,'p':p,'q':q}).set_index('probe')
nos=nosprobes[0]
print('\ntranscriptome-wide asthma_baseline-healthy: p<0.05',int((p<0.05).sum()),'q<0.05',int((q<0.05).sum()),
      'NOS2',res.loc[nos].to_dict(),'rank_p',int((p<res.loc[nos,'p']).sum()+1),'total_probes',len(p))
# Th2 score and correlation in asthma baseline + healthy
E['Th2_z']=E[['POSTN','CLCA1','SERPINB2']].apply(lambda c:(c-c.mean())/c.std()).mean(1)
for label,mask in [('asthma_baseline_only',E.group=='asthma_baseline'),('all_baseline',E.group.isin(['asthma_baseline','healthy','smoker']))]:
    d=E.loc[mask]
    print('spearman NOS2~Th2_z',label,stats.spearmanr(d.raw_NOS2,d.Th2_z,nan_policy='omit'))
# pair identification: numeric prefix + SAGEA / SAGEA2
E['subject']=E.title.str.upper().str.replace(r'2$','',regex=True)
pairs=[]
for subj,dd in E.groupby('subject'):
    base=dd[dd.group=='asthma_baseline']; post=dd[dd.group.isin(['flovent','placebo'])]
    if len(base)==1 and len(post)==1:
        b=base.iloc[0]; q_=post.iloc[0]
        row={'subject':subj,'arm':q_.group,'baseline_sample':b['sample'],'post_sample':q_['sample']}
        for g in genes: row['d_'+g]=q_[g]-b[g]
        row['d_raw_NOS2']=q_.raw_NOS2-b.raw_NOS2
        row['base_raw_NOS2']=b.raw_NOS2
        pairs.append(row)
P=pd.DataFrame(pairs)
print('\npaired subjects',len(P),'arms',P.arm.value_counts().to_dict())
print('paired NOS2 changes by arm')
print(P.groupby('arm').d_raw_NOS2.agg(['count','mean','median','std']).to_string())
f=P.loc[P.arm=='flovent','d_raw_NOS2'].to_numpy(); pl=P.loc[P.arm=='placebo','d_raw_NOS2'].to_numpy()
print('Flovent vs Placebo delta-NOS2 Welch',stats.ttest_ind(f,pl,equal_var=False),'MWU',stats.mannwhitneyu(f,pl,alternative='two-sided'))
print('within-arm paired t Flovent',stats.ttest_1samp(f,0),'Placebo',stats.ttest_1samp(pl,0))
rng=np.random.default_rng(4302); obs=f.mean()-pl.mean(); pool=np.r_[f,pl]
perm=np.array([(lambda z:z[:len(f)].mean()-z[len(f):].mean())(rng.permutation(pool)) for _ in range(20000)])
print('permutation drug-vs-placebo observed',obs,'two-sided p',(1+np.sum(np.abs(perm)>=abs(obs)))/20001)
# paired transcriptome-wide drug vs placebo on change scores, FDR
D=pd.DataFrame(index=X.index)
for r in P.itertuples():
    D[r.subject]=X[r.post_sample]-X[r.base_raw_NOS2 if False else r.baseline_sample] if False else X[r.post_sample]-X[r.baseline_sample]
arm=P.set_index('subject').arm
fa=D.loc[:,arm[arm=='flovent'].index].to_numpy(); pa=D.loc[:,arm[arm=='placebo'].index].to_numpy()
t2,p2=stats.ttest_ind(fa,pa,axis=1,equal_var=False)
q2=multipletests(np.nan_to_num(p2,nan=1),method='fdr_bh')[1]
res2=pd.DataFrame({'probe':X.index,'mean_diff_delta':fa.mean(1)-pa.mean(1),'t':t2,'p':p2,'q':q2}).set_index('probe')
print('\ntranscriptome-wide delta Flovent vs Placebo: p<0.05',int((p2<0.05).sum()),'q<0.05',int((q2<0.05).sum()),
      'NOS2',res2.loc[nos].to_dict(),'rank_p',int((np.nan_to_num(p2,nan=1)<res2.loc[nos,'p']).sum()+1))
for g in genes:
    if 'd_'+g in P:
        ff=P.loc[P.arm=='flovent','d_'+g].to_numpy(); pp=P.loc[P.arm=='placebo','d_'+g].to_numpy()
        print('gene delta',g,'floventmean',float(np.nanmean(ff)),'placebomean',float(np.nanmean(pp)),'welch_p',float(stats.ttest_ind(ff,pp,equal_var=False,nan_policy='omit').pvalue))
# top drug-effect probes for context
print('\ntop 15 probes by drug-vs-placebo delta p')
print(res2.sort_values('p').head(15).to_string())
E.to_csv('/app/analysis/GSE4302_processed.csv',index=False)
P.to_csv('/app/analysis/GSE4302_paired_deltas.csv',index=False)
res.to_csv('/app/analysis/GSE4302_asthma_healthy_allprobes.csv')
res2.to_csv('/app/analysis/GSE4302_flovent_placebo_allprobes.csv')
json.dump({'shape':X.shape,'groups':md.group.value_counts().to_dict(),'probes':{g:probe(g) for g in genes},
           'contrasts':cs,'pairs':P.arm.value_counts().to_dict(),'NOS2_fdr':float(res.loc[nos,'q']),
           'NOS2_p':float(res.loc[nos,'p']),'n_q05':int((q<0.05).sum()),
           'paired':{'flovent_mean':float(f.mean()),'placebo_mean':float(pl.mean()),
                     'welch_p':float(stats.ttest_ind(f,pl,equal_var=False).pvalue),
                     'MWU_p':float(stats.mannwhitneyu(f,pl,alternative='two-sided').pvalue),
                     'perm_p':float((1+np.sum(np.abs(perm)>=abs(obs)))/20001),
                     'fdr_flovent_placebo':float(res2.loc[nos,'q'])}},
          open('/app/analysis/GSE4302_summary.json','w'),indent=1,default=float)

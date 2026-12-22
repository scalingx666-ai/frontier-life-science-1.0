import gzip,re,pandas as pd,numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as smf
path='/app/data/GSE98460_series_matrix.txt.gz'
with gzip.open(path,'rt') as f:
    lines=[]
    for line in f:
        if line.startswith('!series_matrix_table_begin'): break
        lines.append(line.rstrip('\n').split('\t'))
meta={}
for r in lines:
    if r[0].startswith('!Sample_'): meta.setdefault(r[0],[]).append([x.strip('"') for x in r[1:]])
E=pd.read_csv(path,sep='\t',comment='!',index_col=0); E.index=E.index.astype(str)
print('expression',E.shape,'range',E.min().min(),E.max().max(),'samples',len(E.columns))
titles=meta['!Sample_title'][0]; gsms=list(E.columns)
chars=[meta['!Sample_characteristics_ch1'][i] for i in range(6)]
def val(prefix,row): return row.split(': ',1)[1] if row.startswith(prefix) else None
M=pd.DataFrame({'GSM':gsms,'title':titles,'donor':[re.search(r'S1-(\d+)([ML])',t).group(1) for t in titles],
 'compartment':[re.search(r'S1-(\d+)([ML])',t).group(2) for t in titles],
 'age':[int(val('age (years)',chars[2][i])) for i in range(len(gsms))],
 'sex':[val('Sex',chars[3][i]) for i in range(len(gsms))],
 'BMI':[int(val('bmi (kg/m2)',chars[4][i])) for i in range(len(gsms))],
 'side':[val('side',chars[5][i]) for i in range(len(gsms))]})
print('metadata',M.groupby(['compartment','sex']).size().to_dict(),'donors',M.donor.nunique(),'BMI',M.BMI.describe().round(1).to_dict())
pm=pd.read_csv('GPL16686_probe_genes.csv',dtype=str); pg=dict(zip(pm.ID_REF,pm.gene))
genes=['CTSS','MMP1','MMP3','MMP13','ADAMTS5','COL10A1','RUNX2','COL2A1','ACAN','SOX9','COMP','PRG4','IL1B','CXCL8','CTSB','CTSL','CHI3L1']
rows=[]
for g in genes:
    ids=[k for k,v in pg.items() if v==g]
    for k in ids:
        if k in E.index: rows.append((g,k))
print('probes used',rows)
X=pd.DataFrame({f'{g}':E.loc[k].to_numpy() for g,k in rows},index=M.GSM)
# take mean if multiple probes for same gene
X=X.T.groupby(level=0).mean().T
X=X.join(M.set_index('GSM'))
X.to_csv('oa98460_expression.csv')
# paired M-L tests
D=X.pivot_table(index='donor',columns='compartment',values=genes+['BMI','age'])
tests=[]
for g in genes+['BMI','age']:
    diff=D[g]['M']-D[g]['L']
    try: w,p=stats.wilcoxon(diff)
    except ValueError: p=1.0
    t,pt=stats.ttest_1samp(diff,0)
    tests.append(dict(gene=g,mean_M_minus_L=diff.mean(),median=diff.median(),M_higher=(diff>0).sum(),wilcoxon_p=p,t_p=pt))
T=pd.DataFrame(tests); T['q_BH']=multipletests(T.wilcoxon_p,method='fdr_bh')[1]
print('\nPAIRED MEDIAL-LATERAL TESTS\n',T.round(5).to_string(index=False))
# modules based on z scores across 46 samples
ecm=['MMP1','MMP3','MMP13','ADAMTS5','COL10A1','RUNX2']; ana=['COL2A1','ACAN','SOX9','COMP','PRG4']; infl=['IL1B','CXCL8','CTSB','CTSL','CHI3L1']
for name,gs in [('ECMcat',ecm),('anabolic',ana),('inflammatory',infl)]:
    z=(X[gs]-X[gs].mean())/X[gs].std(); X[name]=z.mean(1)
P=X.pivot_table(index='donor',columns='compartment',values=['CTSS','ECMcat','anabolic','inflammatory'])
for name in ['ECMcat','anabolic','inflammatory']:
    diff=P[name]['M']-P[name]['L']; w,p=stats.wilcoxon(diff)
    print('paired module M-L',name,'mean',round(diff.mean(),3),'M higher',int((diff>0).sum()),'of 23','wilcoxon p',p)
# correlations across samples and donor-adjusted residual association
cors=[]
for v in genes[1:]+['ECMcat','anabolic','inflammatory','BMI','age']:
    r,p=stats.spearmanr(X.CTSS,X[v]); cors.append(dict(variable=v,rho=r,p=p))
C=pd.DataFrame(cors); C['q_BH']=multipletests(C.p,method='fdr_bh')[1]
print('\nSPEARMAN CORRELATIONS WITH CTSS (46 OA cartilage samples)\n',C.sort_values('q_BH').round(6).to_string(index=False))
for v in ['ECMcat','anabolic','inflammatory','MMP13','COL2A1']:
    m=smf.ols('CTSS ~ '+v+' + donor + compartment + BMI + age + sex',data=X).fit()
    print('donor+compartment-adjusted association CTSS~',v,'coef',round(m.params[v],4),'p',m.pvalues[v],'R2',round(m.rsquared,3))

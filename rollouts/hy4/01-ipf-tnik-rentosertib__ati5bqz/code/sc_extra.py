import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
sub=pd.read_pickle('/app/analysis/tables/sc_sub.pkl')
x=sub[sub.Diagnosis.isin(['IPF','Control'])]
print('=== TNIK mean CP10k across all annotated cell types (IPF+Control), sorted')
print(x.groupby('celltype').TNIK.mean().sort_values(ascending=False).round(3).to_string())
print('\n=== Myofibroblast TNIK across diagnoses (IPF-like vs control-like ILDs)')
y=sub[sub.celltype=='Myofibroblasts']
print(y.groupby('Diagnosis').TNIK.agg(['count','mean',lambda s:(s>0).mean()]).round(3).to_string())
print('\n=== per-cell-type IPF vs Control: detection-rate Fisher and donor-level pseudobulk t-test')
rows=[]
for ct,g in x.groupby('celltype'):
    a=g[g.Diagnosis=='IPF']; b=g[g.Diagnosis=='Control']
    if len(a)<20 or len(b)<20: continue
    tab=[[int((a.TNIK>0).sum()),int((a.TNIK==0).sum())],[int((b.TNIK>0).sum()),int((b.TNIK==0).sum())]]
    odds,p=stats.fisher_exact(tab)
    pb=g.groupby(['Sample_Name','Diagnosis']).apply(lambda z:pd.Series({'cp10k':z.TNIK.sum()/z.nCount_RNA.sum()*1e4}),include_groups=False).reset_index()
    pi=pb[pb.Diagnosis=='IPF'].cp10k; pc=pb[pb.Diagnosis=='Control'].cp10k
    tt=stats.ttest_ind(pi,pc,equal_var=False) if len(pi)>1 and len(pc)>1 else None
    rows.append((ct,len(a),len(b),(a.TNIK>0).mean(),(b.TNIK>0).mean(),odds,p,len(pi),len(pc),pi.mean(),pc.mean(),tt.pvalue if tt else np.nan))
df=pd.DataFrame(rows,columns=['celltype','n_ipf','n_ctrl','detect_ipf','detect_ctrl','OR','fisher_p','donors_ipf','donors_ctrl','cp10k_ipf','cp10k_ctrl','donor_p'])
df['fisher_q']=multipletests(df.fisher_p,method='fdr_bh')[1]
df['donor_q']=multipletests(df.donor_p.fillna(1),method='fdr_bh')[1]
print(df.round(4).to_string(index=False))
df.to_csv('/app/analysis/tables/sc_celltype_ipf_vs_control.csv',index=False)
print('\n=== negative-control genes: myofibroblast IPF vs control cell-level log2FC')
a=x[(x.celltype=='Myofibroblasts')&(x.Diagnosis=='IPF')];b=x[(x.celltype=='Myofibroblasts')&(x.Diagnosis=='Control')]
for g in ['TNIK','ACTB','GAPDH','B2M','RPL13A','COL1A1','ACTA2','CTHRC1','FN1','POSTN']:
    print(f'  {g:9s} log2FC(mean CP10k)={np.log2((a[g].mean()+.01)/(b[g].mean()+.01)):+.3f}, MW p={stats.mannwhitneyu(a[g],b[g]).pvalue:.3g}')

import pandas as pd, numpy as np
from scipy import stats
import statsmodels.formula.api as smf
E=pd.read_csv('GSE4302_processed.csv'); P=pd.read_csv('GSE4302_paired_deltas.csv')
print('unmatched post samples')
matched=set(P.baseline_sample)|set(P.post_sample)
print(E.loc[(E.group.isin(['flovent','placebo']))&(~E['sample'].isin(matched)),['sample','title','group']].to_string(index=False))
print('\nunmatched baseline samples')
print(E.loc[(E.group=='asthma_baseline')&(~E['sample'].isin(matched)),['sample','title','group']].to_string(index=False))
print('\nbaseline NOS2 by randomized arm')
print(P.groupby('arm').base_raw_NOS2.agg(['count','mean','std','median']).to_string())
print('Welch baseline balance',stats.ttest_ind(P.loc[P.arm=='flovent','base_raw_NOS2'],P.loc[P.arm=='placebo','base_raw_NOS2'],equal_var=False))
D=P.merge(E[['sample','raw_NOS2']],left_on='post_sample',right_on='sample').rename(columns={'raw_NOS2':'post_raw_NOS2'})
D['arm_flovent']=(D.arm=='flovent').astype(int)
m=smf.ols('post_raw_NOS2 ~ arm_flovent + base_raw_NOS2',data=D).fit()
print('\nANCOVA post NOS2 ~ arm + baseline, n',int(m.nobs)); print(m.params.to_dict(),m.pvalues.to_dict(),m.conf_int().loc['arm_flovent'].tolist())
print('\npaired change by arm, exact Wilcoxon-ish sign counts')
for arm,dd in P.groupby('arm'):
 print(arm,'n',len(dd),'neg',int((dd.d_raw_NOS2<0).sum()),'pos',int((dd.d_raw_NOS2>0).sum()))
# SAGEA-only baseline asthma vs healthy comparison, and use healthy subset by title suffix
E['substudy']=np.select([E.title.str.contains('SAGEA',case=False),E.title.str.contains('GOBMUC',case=False),E.title.str.contains('SMOKE',case=False),E.title.str.contains('EXPLANTH')],['SAGEA','GOBMUC','SMOKE','EXPLANTH'],default='other')
print('\nsubstudy by group\n',pd.crosstab(E.substudy,E.group).to_string())
for sub in ['SAGEA','GOBMUC']:
 a=E[(E.group=='asthma_baseline')&(E.substudy==sub)].raw_NOS2
 h=E[(E.group=='healthy')&(E.substudy==sub)].raw_NOS2 if sub=='GOBMUC' else E[(E.group=='healthy')&(E.substudy=='SMOKE')].raw_NOS2
 print('restricted',sub,'asthma n',len(a),'healthy n',len(h),'diff',a.mean()-h.mean() if len(h) else None,'welch p',stats.ttest_ind(a,h,equal_var=False).pvalue if len(h)>1 else None)
# isoform specificity asthma baseline vs healthy
print('\nisoform contrasts asthma_baseline vs healthy')
for g in ['raw_NOS2','NOS1','NOS3','FKBP5','TSC22D3','PTPRC','EPCAM']:
 a=E[E.group=='asthma_baseline'][g]; h=E[E.group=='healthy'][g]
 print(g,'diff',a.mean()-h.mean(),'welch_p',stats.ttest_ind(a,h,equal_var=False,nan_policy='omit').pvalue,'MWU_p',stats.mannwhitneyu(a,h).pvalue)
# correlation of delta NOS2 with delta Th2 genes, flovent arm
print('\nSpearman delta NOS2 ~ delta Th2 composite (Flovent arm)')
d=P[P.arm=='flovent'].copy(); d['d_Th2']=d[['d_POSTN','d_CLCA1','d_SERPINB2']].mean(1)
print(stats.spearmanr(d.d_raw_NOS2,d.d_Th2))

import openpyxl, numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
p='/app/data/raw/jci.insight.148841.sdd1.xlsx'
wb=openpyxl.load_workbook(p,data_only=False)
def row(sheet,row,cols):
    ws=wb[sheet]; x=np.array([ws[f'{c}{row}'].value for c in cols],float); return x[~np.isnan(x)]
def pval(a,b,equal=True): return stats.ttest_ind(a,b,equal_var=equal).pvalue
s4='Source Data for Figure 4'; cols='BCDEFGHI'
f4p=[pval(row(s4,6,cols),row(s4,7,cols)),pval(row(s4,15,cols),row(s4,16,cols)),pval(row(s4,24,cols),row(s4,25,cols)),pval(row(s4,33,cols),row(s4,34,cols))]
print('Figure 4 raw two-sided p',f4p,'Holm',multipletests(f4p,method='holm')[1].tolist())
s6='Source Data for Figure 6A'; cols='BCD'
g6=[row(s6,r,cols) for r in [6,7,8]]
pairs=[(0,1),(0,2),(1,2)]
for equal in [True,False]:
    ps=[pval(g6[i],g6[j],equal) for i,j in pairs]
    print('HEK',('equal-var' if equal else 'Welch'),'raw',ps,'Holm',multipletests(ps,method='holm')[1].tolist())
g6b=[row(s6,r,cols) for r in [21,22,23]]
for equal in [True,False]:
    ps=[pval(g6b[0],g6b[i],equal) for i in [1,2]]
    print('CFBE',('equal-var' if equal else 'Welch'),'raw',ps,'Holm',multipletests(ps,method='holm')[1].tolist())

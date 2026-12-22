import gzip,numpy as np,pandas as pd,os
from scipy import stats
files={
'human_male1':'data/large/GSM6276892_male_1_normalized_expression_matrix.csv.gz',
'human_female2':'data/large/GSM6276895_female_2_normalized_expression_matrix.csv.gz',
'mouse_control_EC':'data/large/GSM6276896_10X_ec_ct_normalized_expression_matrix.csv.gz',
'mouse_AR_EC':'data/large/GSM6276897_10X_ec_ar_normalized_expression_matrix.csv.gz',
}
human=['HRH1','HRH2','HRH3','HRH4','HDC','HNMT','PECAM1','CDH5','KDR','VWF','SNAP25','PRPH','TUBB3','KIT','CPA3','FCER1A','PTPRC','ACTA2','COL1A1']
mouse=['Hrh1','Hrh2','Hrh3','Hrh4','Hdc','Hnmt','Pecam1','Cdh5','Kdr','Vwf','Snap25','Prph','Tubb3','Kit','Cpa3','Fcer1a','Ptprc','Acta2','Col1a1']
for name,path in files.items():
 want=set(human if name.startswith('human') else mouse)
 rows={}; ncol=None
 with gzip.open(path,'rt') as f:
  header=f.readline().rstrip('\n').split(','); ncol=len(header)-1
  for line in f:
   parts=line.rstrip('\n').split(',')
   g=parts[0].strip('"')
   if g in want:
    rows[g]=np.array([float(v) if v else np.nan for v in parts[1:]])
 print('\nDATA',name,'cells',ncol,'gene rows total seen',len(rows),'of',len(want),'missing',sorted(want-set(rows)))
 R=pd.DataFrame(rows)
 summary=[]
 for g in R.columns:
  v=R[g]; summary.append([g,int((v>0).sum()),round(100*(v>0).mean(),1),round(v.mean(),3),round(v[v>0].mean(),3),round(v.quantile(.95),3),round(v.max(),3)])
 print(pd.DataFrame(summary,columns=['gene','detected','pct','mean','mean_positive','p95','max']).to_string(index=False))
 R.to_csv(f'analysis/GSE207086_{name}_selected_expression.tsv.gz',sep='\t',index=False,compression='gzip')
 if name.startswith('human') and 'HRH1' in R:
  endo=np.log1p(R[[g for g in ['PECAM1','CDH5','KDR','VWF'] if g in R]]).mean(axis=1)
  print('HRH1 vs endothelial-marker score Spearman rho',round(stats.spearmanr(R.HRH1,endo).statistic,3),'p',stats.spearmanr(R.HRH1,endo).pvalue)

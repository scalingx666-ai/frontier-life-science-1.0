import requests,pandas as pd,numpy as np
from scipy.stats import mannwhitneyu
def get(gid):
 d=requests.get('https://gtexportal.org/api/v2/expression/geneExpression',params={'gencodeId':gid,'datasetId':'gtex_v8','itemsPerPage':100000}).json()['data']
 return {x['tissueSiteDetailId']:np.array(x['data'],float) for x in d}
for gid,sym in [('ENSG00000140284.10','SLC27A2'),('ENSG00000131473.16','ACLY')]:
 e=get(gid); print('\n===',sym,'tissues',len(e))
 for t in ['Liver','Pituitary','Kidney_Cortex','Artery_Aorta','Artery_Coronary','Artery_Tibial','Muscle_Skeletal','Heart_Left_Ventricle','Whole_Blood']:
  a=e[t]; print(t,'n',len(a),'median',np.median(a),'mean',a.mean(),'q90',np.quantile(a,.9),'>10TPM',np.mean(a>10))
 if sym=='SLC27A2':
  l=e['Liver']
  for t in ['Pituitary','Kidney_Cortex','Artery_Aorta','Artery_Coronary','Artery_Tibial','Muscle_Skeletal','Heart_Left_Ventricle','Whole_Blood']:
   u=mannwhitneyu(l,e[t],alternative='greater'); auc=u.statistic/(len(l)*len(e[t]))
   print('Liver >',t,'MWU p',u.pvalue,'AUC',auc,'ratio medians',np.median(l)/max(np.median(e[t]),1e-3))

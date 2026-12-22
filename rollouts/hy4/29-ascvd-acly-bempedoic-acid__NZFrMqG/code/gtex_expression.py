import requests,pandas as pd
ids=['ENSG00000140284.10','ENSG00000131473.16','ENSG00000186951.16','ENSG00000113161.15']
for gid in ids:
 d=requests.get('https://gtexportal.org/api/v2/expression/medianGeneExpression',params={'gencodeId':gid,'datasetId':'gtex_v8','itemsPerPage':250}).json()['data']
 x=pd.DataFrame(d)[['tissueSiteDetailId','median','geneSymbol']].sort_values('median',ascending=False)
 print('\n===',gid,x.geneSymbol.iloc[0],'tissues',len(x),'median range',x['median'].min(),x['median'].max())
 print(x.head(10).to_string(index=False))
 if gid.startswith('ENSG00000140284'):
  liver=x[x.tissueSiteDetailId=='Liver']['median'].iloc[0]; total=x['median'].sum(); second=x['median'].iloc[1]
  print('Liver TPM',liver,'fraction of sum',liver/total,'fold over second',liver/second,'fold over median',liver/x['median'].median())
  for t in ['Artery_Aorta','Artery_Coronary','Artery_Tibial','Muscle_Skeletal','Whole_Blood','Heart_Left_Ventricle','Adipose_Visceral_Omentum']:
   v=x[x.tissueSiteDetailId==t]['median']; print(t,v.iloc[0] if len(v) else None,'liver/fold',liver/(v.iloc[0]+0.01) if len(v) else None)
 if gid.startswith('ENSG00000131473'):
  for t in ['Liver','Artery_Aorta','Artery_Coronary','Artery_Tibial','Muscle_Skeletal','Whole_Blood']:
   print(t,x[x.tissueSiteDetailId==t]['median'].iloc[0])
 x.to_csv(f'/app/analysis/GTEx_v8_median_{x.geneSymbol.iloc[0]}.tsv',sep='\t',index=False)

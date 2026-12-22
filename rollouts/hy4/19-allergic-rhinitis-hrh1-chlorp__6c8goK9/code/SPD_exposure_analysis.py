import pandas as pd,numpy as np,re
f='data/SPD_MOESM4.xlsx'
D2=pd.read_excel(f,sheet_name='S Data 2',header=2)
D1=pd.read_excel(f,sheet_name='S Data 1',header=2)
print('S Data 2',D2.shape,'S Data 1',D1.shape)
print('D2 columns',D2.columns.tolist())
print('D1 columns',D1.columns.tolist())
# locate chlorphenamine by InChIKey and name
for name,df,col in [('D2',D2,'drugcentral name'),('D1',D1,'name')]:
 s=df[df[col].astype(str).str.contains('chlorphen',case=False,na=False)]
 print('\n',name,'name matches',len(s)); print(s.to_string(index=False,max_colwidth=40))
 if 'inchi_key' in df.columns:
  s2=df[df.inchi_key.astype(str).str.contains('SOYKEARSMXGVTM',na=False)]
  print('InChIKey matches',len(s2)); print(s2.to_string(index=False,max_colwidth=40))
 elif 'drugcentral inchikey' in df.columns:
  s2=df[df['drugcentral inchikey'].astype(str).str.contains('SOYKEARSMXGVTM',na=False)]
  print('InChIKey matches',len(s2)); print(s2.to_string(index=False,max_colwidth=40))

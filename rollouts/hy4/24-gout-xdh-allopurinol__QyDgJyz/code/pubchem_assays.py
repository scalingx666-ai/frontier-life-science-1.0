import requests,json,pandas as pd,pathlib
out={}
for name,cid in [('allopurinol',135401907),('oxypurinol',135398752)]:
 j=requests.get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/assaysummary/JSON',timeout=60).json()
 cols=j['Table']['Columns']['Column']; rows=[dict(zip(cols,rr['Cell'])) for rr in j['Table']['Row']]
 d=pd.DataFrame(rows); out[name]=d
 d.to_csv(f'/app/analysis/tables/pubchem_assays_{name}.tsv',sep='\t',index=False)
 print('\n',name,'rows',len(d),'AIDs',d.AID.nunique())
 print('columns',cols)
 # target accession / gene id and assay name patterns
 print(d.groupby(['Target Accession','Target GeneID'],dropna=False).size().sort_values(ascending=False).head(20))
 mask=d.apply(lambda r: any('xanthine' in str(v).lower() or 'XDH' in str(v) for v in r),axis=1)
 print('xanthine mentions',mask.sum(),'AIDs',sorted(d[mask].AID.unique())[:50])
 print(d[mask][['AID','Activity Outcome','Target Accession','Target GeneID','Activity Value [uM]','Activity Name','Assay Name','Assay Type','Assay Source']].to_string(index=False,max_colwidth=100))

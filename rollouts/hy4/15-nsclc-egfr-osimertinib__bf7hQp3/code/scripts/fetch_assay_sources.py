import json,pandas as pd,requests,time
j=json.load(open('/tmp/assaysummary.json'))['Table']; cols=j['Columns']['Column']; d=pd.DataFrame([dict(zip(cols,r['Cell'])) for r in j['Row']])
d['Activity Value [uM]']=pd.to_numeric(d['Activity Value [uM]'],errors='coerce')
e=d[(d['Target Accession']=='P00533')&(d['Activity Value [uM]'].notna())].copy()
aids=sorted(set(map(int,e.AID)))
out=[]
for k in range(0,len(aids),20):
 batch=aids[k:k+20]
 u='https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/'+','.join(map(str,batch))+'/description/JSON'
 r=requests.get(u,timeout=60); r.raise_for_status()
 for c in r.json()['PC_AssayContainer']:
  de=c['assay']['descr']
  out.append({'AID':str(de['aid']['id']),'source':de['aid_source']['db']['name'],'name':de.get('name',''),'project_category':de.get('project_category'),'xref':json.dumps(de.get('xref',[]))[:500]})
s=pd.DataFrame(out).drop_duplicates('AID')
s.to_csv('/app/data/pubchem_assay_sources.csv',index=False)
print('AIDs',len(aids),'descriptions',len(s))
print(s.source.value_counts().to_string())
print('\nNon ChEMBL/BindingDB:')
print(s[~s.source.isin(['ChEMBL','BindingDB'])][['AID','source','name']].to_string(index=False))

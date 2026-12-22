import requests,json,pandas as pd,pathlib
u='https://sabio.h-its.org/api/ft/proxy-select'
res={}
for q in ['allopurinol','oxypurinol','ECNumber:"1.17.1.4"','ECNumber:"1.17.3.2"']:
 j=requests.get(u,params={'q':q,'df':'Everything','wt':'json','rows':1000},timeout=60).json()
 docs=j['response']['docs']; res[q]=docs
 print('\n###',q,'entries',len(docs))
 for d in docs:
  x=json.loads(d['Json'])
  kl=x.get('kineticlaw',{})
  params=[(p.get('parameter_type',{}).get('name'),p.get('start_value'),p.get('standard_deviation'),p.get('unit',{}).get('name'),p.get('species',{}).get('species_key')) for p in kl.get('parameter',[]) if p.get('role')=='Constant']
  print(x['id'],'|',x['reaction']['equation'],'|',x['enzyme_description'].get('ec_number'),x['general']['organism']['name'],x['enzyme_description'].get('proteins'),'|',kl.get('kinlaw_type',{}).get('name'),'|',params)
pathlib.Path('/app/analysis/tables/sabio_docs.json').write_text(json.dumps(res))

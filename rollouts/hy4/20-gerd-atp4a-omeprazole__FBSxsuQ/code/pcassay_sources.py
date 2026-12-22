import requests,json
ids=[165460,79088,78913,78907,78904,78895,78892,78891,78888,78877,78730,1346922,183860,165464,1070215,1688524]
for aid in ids:
 try:
  r=requests.get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/description/JSON',timeout=20)
  d=r.json()['PC_AssayContainer'][0]['assay']['descr'];a=d.get('aid_source',{})
  print(aid,'|',d.get('name'),'|',a,'|',str(d.get('comment'))[:120].replace('\n',' '))
 except Exception as e:print(aid,e,r.text[:100] if 'r' in locals() else '')

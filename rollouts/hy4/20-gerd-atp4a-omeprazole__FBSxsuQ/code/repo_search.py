import requests,json
# Zenodo
for q in ['omeprazole AND ATPase','omeprazole AND gastric','"H+/K+-ATPase"','"intragastric pH" AND omeprazole']:
 try:
  d=requests.get('https://zenodo.org/api/records',params={'q':q,'size':10},timeout=30).json()
  print('\nZENODO',q,'hits',d.get('hits',{}).get('total'))
  for h in d.get('hits',{}).get('hits',[]): print(h['id'],h['metadata'].get('title'))
 except Exception as e: print('zen err',e)
# Figshare
for q in ['omeprazole ATPase','omeprazole gastric pH','H+/K+-ATPase']:
 try:
  d=requests.post('https://api.figshare.com/v2/articles/search',json={'search_for':q,'limit':20},timeout=30).json()
  print('\nFIGSHARE',q,len(d))
  for x in d:print(x.get('id'),x.get('title'))
 except Exception as e: print('fig err',e)
# Biostudies
for q in ['omeprazole ATPase','omeprazole gastric pH']:
 try:
  d=requests.get('https://www.ebi.ac.uk/biostudies/api/v1/search',params={'query':q,'pageSize':10},timeout=30).json()
  print('\nBIOSTUDIES',q,d.get('totalHits'),[(x.get('accession'),x.get('title')) for x in d.get('hits',[])])
 except Exception as e: print('bio err',e)

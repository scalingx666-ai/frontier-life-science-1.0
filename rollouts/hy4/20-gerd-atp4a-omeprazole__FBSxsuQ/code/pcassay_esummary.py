import requests,json,re
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
t='omeprazole AND ATPase'
j=requests.get(base+'esearch.fcgi',params={'db':'pcassay','retmode':'json','retmax':500,'term':t},timeout=30).json()['esearchresult']
ids=j['idlist']; print('count',j['count'],'ret',len(ids))
d=requests.get(base+'esummary.fcgi',params={'db':'pcassay','retmode':'json','id':','.join(ids)},timeout=60).json()['result']
print('keys',d.keys())
for uid in d.get('uids',[]):
 x=d[uid]
 print(uid,'|',x.get('assaysource'),'|',x.get('name'),'|',x.get('target'),'|',x.get('activityoutcomemethod'))

import requests,json,re,time
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
term='omeprazole'
ids=[]
for start in range(0,700,200):
 j=requests.get(base+'esearch.fcgi',params={'db':'gds','retmode':'json','retmax':200,'retstart':start,'term':term},timeout=30).json()['esearchresult']
 ids+=j['idlist']
print('ids',len(ids))
sums={}
for i in range(0,len(ids),150):
 chunk=','.join(ids[i:i+150])
 d=requests.get(base+'esummary.fcgi',params={'db':'gds','retmode':'json','id':chunk},timeout=30).json()['result']
 sums.update({k:v for k,v in d.items() if k!='uids'})
json.dump(sums,open('/app/analysis/tables/gds_omeprazole_summaries.json','w'),indent=1)
pat=re.compile(r'acid|pH|parietal|histamine|gastrin|secret|stomach|gastric|organoid|GERD|reflux|ulcer',re.I)
for uid,d in sums.items():
 text=' '.join(str(d.get(k,'')) for k in ['title','summary','gds','gpl','taxon','entrytype','gdstype'])
 if pat.search(text) and d.get('entrytype')=='GSE':
  print('\n',d['accession'],'|',d['title'],'|',d['gdstype'],'|',d['taxon'],'|',len(d.get('samples',[])),'samples')
  print(' ',d.get('summary','')[:500])

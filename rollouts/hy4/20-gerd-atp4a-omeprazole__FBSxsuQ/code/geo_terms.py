import requests,re,json
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
terms=['"ATP4A"','"ATP4B"','"H+/K+-ATPase"','"gastric acid"','"parietal cell"','"histamine" AND gastric','"gastrin" AND omeprazole','"acid secretion"','"gastric pH"','"proton pump" AND omeprazole','"GERD" AND pH','"peptic ulcer" AND omeprazole','"omeprazole" AND "pH"']
for term in terms:
 j=requests.get(base+'esearch.fcgi',params={'db':'gds','retmode':'json','retmax':200,'term':term},timeout=30).json()['esearchresult']
 ids=j['idlist']
 print('\n###',term,'count',j['count'])
 if not ids: continue
 sums=requests.get(base+'esummary.fcgi',params={'db':'gds','retmode':'json','id':','.join(ids)},timeout=30).json()['result']
 for uid in sums.get('uids',[]):
  d=sums[uid]
  if d.get('entrytype')!='GSE':continue
  print(d['accession'],'|',d['title'][:160],'|',d['gdstype'],'|',d['taxon'],'|',len(d.get('samples',[])),'|',d.get('suppfile',''))

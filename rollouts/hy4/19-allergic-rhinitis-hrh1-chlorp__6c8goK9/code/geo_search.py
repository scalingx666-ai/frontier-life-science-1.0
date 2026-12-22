import requests, json, urllib.parse, time
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
queries=[
 '"allergic rhinitis"[All Fields] AND "Homo sapiens"[Organism]',
 '"nasal allergen challenge"[All Fields]',
 '"nasal mucosa"[All Fields] AND "single cell"[All Fields]',
 '"nasal epithelium"[All Fields] AND histamine[All Fields]',
 '"chlorphenamine"[All Fields]',
 '"chlorpheniramine"[All Fields]',
 'HRH1[All Fields] AND nasal[All Fields]',
 '"trigeminal ganglion"[All Fields] AND "single cell"[All Fields]',
 '"human nasal"[All Fields] AND "single-cell"[All Fields]',
 '"allergic rhinitis"[All Fields] AND "single-cell"[All Fields]',
]
for q in queries:
 r=requests.get(base+'esearch.fcgi',params={'db':'gds','term':q,'retmax':30,'retmode':'json'},timeout=30)
 ids=r.json().get('esearchresult',{}).get('idlist',[])
 print('\nQUERY',q,'count',r.json().get('esearchresult',{}).get('count'),'ids',','.join(ids))
 if ids:
  s=requests.get(base+'esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=30).json()
  for uid in ids:
   d=s['result'][uid]
   print(uid, d.get('accession'), d.get('title','')[:140], '|', d.get('gds'), '|', d.get('gse'), '|', d.get('n_samples'), '|', d.get('gpl'), '|', d.get('organism'), '|', d.get('gdstype'))

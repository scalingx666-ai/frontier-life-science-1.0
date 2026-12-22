import requests,time
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
qs=[
 'histamine[All Fields] AND endothel*[All Fields] AND "Homo sapiens"[Organism]',
 'histamine[All Fields] AND "H1 receptor"[All Fields]',
 'HRH1[All Fields] AND (antagonist[All Fields] OR inhibitor[All Fields] OR knockdown[All Fields])',
 '"chlorpheniramine"[All Fields] AND (H1[All Fields] OR histamine[All Fields])',
 '"histamine challenge"[All Fields]',
 '"nasal provocation"[All Fields] AND histamine[All Fields]',
 '"allergic rhinitis"[All Fields] AND histamine[All Fields] AND "Homo sapiens"[Organism]',
 'histamine[All Fields] AND "vascular permeability"[All Fields]',
 'histamine[All Fields] AND (CRISPR[All Fields] OR siRNA[All Fields] OR shRNA[All Fields])',
]
for q in qs:
 r=requests.get(base+'esearch.fcgi',params={'db':'gds','term':q,'retmax':40,'retmode':'json'},timeout=30).json()['esearchresult']
 ids=r['idlist']; print('\nQUERY',q,'count',r['count'])
 if ids:
  s=requests.get(base+'esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=30).json()
  for uid in ids:
   d=s['result'][uid]
   print(uid,d.get('accession'),'|',d.get('title','')[:150],'| n',d.get('n_samples'),'|',d.get('gdstype'))

import requests, xml.etree.ElementTree as ET, json, sys
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
queries=[
 'osteoarthritis[All Fields] AND "single cell"[All Fields] AND "Homo sapiens"[Organism] AND GSE[Filter]',
 'osteoarthritis[All Fields] AND chondrocyte[All Fields] AND "Homo sapiens"[Organism] AND GSE[Filter]',
 'cartilage[All Fields] AND osteoarthritis[All Fields] AND "expression profiling by array"[DataSet Type] AND "Homo sapiens"[Organism]',
 'riluzole[All Fields] AND GSE[Filter]',
 'cathepsin S[All Fields] AND osteoarthritis[All Fields]',
]
for q in queries:
    r=requests.get(base+'esearch.fcgi',params={'db':'gds','term':q,'retmax':100}).text
    ids=re.findall(r'<Id>(\d+)</Id>',r) if (re:=__import__('re')) else []
    print('\nQUERY',q,'COUNT',re.search(r'<Count>(\d+)</Count>',r).group(1),'IDS',len(ids))
    if not ids: continue
    s=requests.get(base+'esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'}).json()
    for uid in ids:
        d=s['result'][uid]
        print(uid,d.get('accession'),d.get('gds'),d.get('gse'),d.get('ptechtype'),d.get('n_samples'),d.get('taxon'),repr(d.get('title'))[:170])

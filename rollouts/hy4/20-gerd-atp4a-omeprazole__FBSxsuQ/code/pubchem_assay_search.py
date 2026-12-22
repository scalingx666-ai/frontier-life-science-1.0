import requests,json
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
terms=['omeprazole AND "H+/K+-ATPase"','omeprazole AND ATPase','"gastric H,K-ATPase"','"H+/K+-ATPase"','ATP4A','"proton pump" AND omeprazole','omeprazole[Title]']
for t in terms:
 j=requests.get(base+'esearch.fcgi',params={'db':'pcassay','retmode':'json','retmax':100,'term':t},timeout=30).json()['esearchresult']
 print('\n###',t,'count',j['count'],'ids',','.join(j['idlist'][:30]))

import requests, json
Q=['fever AND LPS','PTGS2 AND knockout','cyclooxygenase AND hypothalamus','prostaglandin AND hypothalamus','indomethacin','ibuprofen','PGE2 AND dorsal root ganglion','CFA AND dorsal root ganglion','nociceptor AND inflammation','LPS AND hypothalamus','PTGS2 AND LPS','COX-2 AND brain','arachidonic AND fever']
out={}
for q in Q:
    r=requests.get('https://www.ebi.ac.uk/biostudies/api/v1/search',params={'query':q,'pageSize':50},timeout=30).json()
    hits=[(h.get('accession'),(h.get('title') or '')[:110]) for h in (r.get('hits') or []) if (h.get('accession') or '').startswith('E-GEOD')]
    out[q]=hits
    print('===',q,'total',r.get('totalHits'),'E-GEOD',len(hits))
    for h in hits[:25]: print('   ',h[0],h[1])
json.dump(out,open('tables/biostudies_search.json','w'),indent=1)

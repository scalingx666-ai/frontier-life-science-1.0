import requests,json
Q=['fever AND prostaglandin','PGE2 AND fever','ibuprofen AND fever','LPS AND body temperature','hyperalgesia AND PGE2','nociceptor AND prostaglandin','COX-2 AND fever','antipyretic']
for q in Q:
    r=requests.get('https://www.ebi.ac.uk/biostudies/api/v1/search',params={'query':q,'pageSize':30},timeout=40).json()
    print('===',q,'total',r.get('totalHits'))
    for h in (r.get('hits') or [])[:15]: print('   ',h.get('accession'),(h.get('title') or '')[:120],h.get('type'))

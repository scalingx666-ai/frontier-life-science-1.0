import requests
terms=['omeprazole AND "peptic ulcer"','omeprazole AND "duodenal ulcer"','omeprazole AND "gastric ulcer"','omeprazole AND "erosive esophagitis"','omeprazole AND "GERD"']
for t in terms:
 d=requests.get('https://clinicaltrials.gov/api/v2/studies',params={'query.term':t,'pageSize':100,'format':'json'},timeout=30).json()
 hits=[s for s in d.get('studies',[]) if s.get('hasResults')]
 print('\n###',t,'n',len(d.get('studies',[])),'with results',len(hits))
 for s in hits: print(s['protocolSection']['identificationModule']['nctId'],s['protocolSection']['identificationModule']['briefTitle'])

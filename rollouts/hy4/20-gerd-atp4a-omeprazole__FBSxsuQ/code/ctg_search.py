import requests,json
terms=['omeprazole AND pentagastrin','omeprazole AND "acid output"','omeprazole AND histamine AND gastric','omeprazole AND "sham feeding"','omeprazole AND "gastric acid secretion"','omeprazole AND pH AND crossover']
for t in terms:
 d=requests.get('https://clinicaltrials.gov/api/v2/studies',params={'query.term':t,'pageSize':100,'format':'json'},timeout=30).json()
 print('\n###',t,len(d.get('studies',[])))
 for s in d.get('studies',[])[:30]:
  p=s['protocolSection']; i=p['identificationModule']
  print(i['nctId'],s.get('hasResults'),i.get('briefTitle'))

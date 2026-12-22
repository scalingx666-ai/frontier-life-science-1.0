import requests,numpy as np
from scipy import stats
j=requests.get('https://clinicaltrials.gov/api/v2/studies/NCT02246166',timeout=30).json()
oms=j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
for o in oms:
 if any(k in o['title'].lower() for k in ['sneezing','runny nose','symptom severity']):
  print('\n',o['title'])
  for c in o['classes']:
   ms=c['categories'][0]['measurements']; d={m['groupId']:m for m in ms}
   a,b=d['OG000'],d['OG001']; va,sa,vb,sb=float(a['value']),float(a['spread']),float(b['value']),float(b['spread'])
   diff=va-vb; se=np.sqrt(sa**2+sb**2); z=diff/se; p=2*stats.norm.sf(abs(z))
   print(c['title'],'test-placebo',round(diff,3),'SE',round(se,3),'z',round(z,2),'p',round(p,4),'n',[x['value'] for x in o['denoms'][0]['counts']])

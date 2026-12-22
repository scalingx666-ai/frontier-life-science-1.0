import json
from scipy.stats import fisher_exact
# omeprazole vs H2 antagonist, erosive esophagitis healing
d=json.load(open('/app/data/raw/NCT01499368.json'))
om=d['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][0]
vals={}
for cl in om['classes']:
 for c in cl['categories']:
  for m in c['measurements']:vals[(m['groupId'],c['title'])]=float(m['value'])
print('NCT01499368 healing counts')
for g,title in [(g['id'],g['title']) for g in om['groups']]:
 print(g,title,vals[(g,'Recovered')],vals[(g,'Not recovered')],'rate',round(100*vals[(g,'Recovered')]/(vals[(g,'Recovered')]+vals[(g,'Not recovered')]),2))
for g in ['OG000','OG001']:
 t=[[vals[('OG002','Recovered')],vals[('OG002','Not recovered')]],[vals[(g,'Recovered')],vals[(g,'Not recovered')]]]
 print('omeprazole vs',g,'OR',fisher_exact(t)[0],'p',fisher_exact(t)[1])
# placebo-controlled PPI ulcer prevention
e=json.load(open('/app/data/raw/NCT00441727.json'))
o=e['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][0]
v={m['groupId']:float(m['value']) for cl in o['classes'] for c in cl['categories'] for m in c['measurements']}
print('\nNCT00441727 peptic-ulcer occurrence percent',v,'relative risks vs placebo',{k:round(v[k]/v['OG002'],3) for k in ['OG000','OG001']},'absolute risk reductions',{k:round(v['OG002']-v[k],2) for k in ['OG000','OG001']})

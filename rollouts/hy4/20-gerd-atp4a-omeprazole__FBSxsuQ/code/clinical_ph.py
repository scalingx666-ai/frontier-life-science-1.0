import json,numpy as np,pandas as pd
from scipy.stats import ttest_ind_from_stats
from math import sqrt
rows=[]
for nct in ['NCT00674115','NCT00765206','NCT01077076']:
 d=json.load(open(f'/app/data/raw/{nct}.json'));rs=d['resultsSection'];p=d['protocolSection']
 groups={g['id']:g['title'] for g in rs['outcomeMeasuresModule']['outcomeMeasures'][0].get('groups',[])}
 print('\n###',nct,'enrollment',p['designModule']['enrollmentInfo']['count'],'design',p['designModule']['designInfo'])
 for om in rs['outcomeMeasuresModule']['outcomeMeasures']:
  print('OUTCOME',om['title'])
  vals={}
  for cl in om.get('classes',[]):
   for cat in cl.get('categories',[]):
    for m in cat.get('measurements',[]):
     vals[(cl.get('title'),m['groupId'])]=float(m['value']);print(' ',cl.get('title'),groups.get(m['groupId'],m['groupId']),m['value'],('SD '+str(m.get('spread')) if m.get('spread') else ''))
  if any('change from baseline' in str(x[0]).lower() for x in vals):
   for gid,title in groups.items():
    day=vals.get(('Day 7 Score',gid));delta=next((v for (title,g),v in vals.items() if title and 'change from baseline' in title.lower() and g==gid),None)
    if day is not None and delta is not None:
     print(' DERIVED',title,'baseline pH',round(day-delta,3),'H+ fold-equivalent',round(10**delta,1))
     rows.append({'nct':nct,'group':title,'day7_pH':day,'delta_pH':delta,'baseline_pH':day-delta,'H_fold_equiv':10**delta})
  else:
   # placebo-controlled mean outcome
   vals2={m['groupId']:float(m['value']) for cl in om.get('classes',[]) for cat in cl.get('categories',[]) for m in cat.get('measurements',[])}
   sds={m['groupId']:float(m['spread']) for cl in om.get('classes',[]) for cat in cl.get('categories',[]) for m in cat.get('measurements',[]) if m.get('spread')}
   n=p['designModule']['enrollmentInfo']['count']
   for gid,title in groups.items():
    if gid=='OG002':continue
    diff=vals2[gid]-vals2['OG002']
    pooled=sqrt((sds[gid]**2+sds['OG002']**2)/2)
    t,pv=ttest_ind_from_stats(vals2[gid],sds[gid],n,vals2['OG002'],sds['OG002'],n,equal_var=False)
    print(' DERIVED',title,'vs placebo pp',round(diff,3),'Cohen d',round(diff/pooled,2),'Welch t',round(t,2),'p',f'{pv:.3g}')
    rows.append({'nct':nct,'group':title,'percent_time_pH_gt4':vals2[gid],'placebo_pp_diff':diff,'cohen_d':diff/pooled,'welch_p':pv})
pd.DataFrame(rows).to_csv('/app/analysis/tables/clinical_ph_summary.tsv',sep='\t',index=False)
print('\nSAVED');print(pd.DataFrame(rows).round(4).to_string(index=False))

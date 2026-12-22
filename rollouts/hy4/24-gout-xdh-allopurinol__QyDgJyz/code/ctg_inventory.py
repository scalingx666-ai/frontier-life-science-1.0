import requests,json,pathlib
ids=['NCT01451645','NCT00829829','NCT00958438','NCT00102440','NCT00174915','NCT01391325','NCT02956278','NCT01988402','NCT02579096','NCT01101035','NCT00175019']
out={}
for n in ids:
 r=requests.get('https://clinicaltrials.gov/api/v2/studies/'+n,timeout=60)
 if not r.ok: print(n,r.status_code); continue
 j=r.json(); out[n]=j
 ps=j['protocolSection']; rs=j.get('resultsSection',{})
 print('\n###',n,ps['identificationModule']['briefTitle'])
 print('status',ps['statusModule'].get('overallStatus'),'start',ps['statusModule'].get('startDateStruct'),'completion',ps['statusModule'].get('completionDateStruct'))
 print('arms',[(a.get('label'),a.get('type')) for a in ps.get('armsInterventionsModule',{}).get('armGroups',[])])
 for o in rs.get('outcomeMeasuresModule',{}).get('outcomeMeasures',[]):
  print(' OUT',o.get('type'),o.get('title'),'|',o.get('timeFrame'),'| units',o.get('unitOfMeasure'),'param',o.get('paramType'))
  for c in o.get('classes',[])[:2]:
   print('  CLASS',c.get('title'),[(g.get('title'),[(v.get('paramValue'),v.get('value')) for v in g.get('values',[])][:3]) for g in c.get('categories',[])[:2]])
pathlib.Path('/app/analysis/tables/ctg_studies.json').write_text(json.dumps(out,indent=2))

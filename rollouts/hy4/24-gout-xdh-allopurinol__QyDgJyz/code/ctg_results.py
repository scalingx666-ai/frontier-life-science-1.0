import json,pandas as pd
j=json.load(open('/app/analysis/tables/ctg_studies.json'))
rows=[]
for nct,s in j.items():
 for oi,o in enumerate(s.get('resultsSection',{}).get('outcomeMeasuresModule',{}).get('outcomeMeasures',[])):
  groups={g['id']:g['title'] for g in o.get('groups',[])}
  denoms={}
  for d in o.get('denoms',[]):
   for c in d.get('counts',[]): denoms[(c['groupId'],d.get('units'))]=c.get('value')
  cls=o.get('classes',[])
  if not cls:
   rows.append(dict(nct=nct,outcome_index=oi,type=o.get('type'),title=o.get('title'),timeFrame=o.get('timeFrame'),units=o.get('unitOfMeasure'),param=o.get('paramType'),classTitle='',categoryTitle='',group='',value=None,denom=None,denomUnits=None,spreadType='',spreadValue=None))
  for ci,c in enumerate(cls):
   for ca in c.get('categories',[]):
    for m in ca.get('measurements',[]):
     gid=m.get('groupId')
     rows.append(dict(nct=nct,outcome_index=oi,type=o.get('type'),title=o.get('title'),timeFrame=o.get('timeFrame'),units=o.get('unitOfMeasure'),param=o.get('paramType'),classTitle=c.get('title',''),categoryTitle=ca.get('title',''),group=groups.get(gid,gid),value=m.get('value'),denom=denoms.get((gid,'Participants')),denomUnits='Participants',spreadType=m.get('spreadType'),spreadValue=m.get('spreadValue')))
d=pd.DataFrame(rows)
d.to_csv('/app/analysis/tables/ctg_outcome_results.tsv',sep='\t',index=False)
print('rows',len(d),'studies',d.nct.nunique(),'outcomes',d.groupby('nct').outcome_index.nunique().to_dict())
for nct in ['NCT00174915','NCT00175019','NCT02956278','NCT01391325','NCT01451645','NCT02579096']:
 x=d[d.nct==nct]
 print('\n###',nct)
 for oi,g in x.groupby('outcome_index'):
  print(g.iloc[0].type,g.iloc[0].title,'|',g.iloc[0].timeFrame,'|',g.iloc[0].units)
  print(g[['classTitle','categoryTitle','group','value','denom','spreadValue']].to_string(index=False,max_colwidth=50))

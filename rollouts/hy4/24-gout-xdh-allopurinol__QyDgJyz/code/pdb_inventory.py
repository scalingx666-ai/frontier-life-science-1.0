import requests, json, concurrent.futures, pathlib, time
ids=['9E1F','9E18','9E19','9E1A','9E1B','9E1C','9E1D','9E1E','9E1G','9E1H','3BDJ','8Q6N','8J79','1JRP','3L8W','3AMZ','2E3T','3NRZ','1FO4','3UNC','3UNI','3AM9','3B9J']
s=requests.Session()
def get(url):
 for k in range(3):
  r=s.get(url,timeout=30)
  if r.ok: return r.json()
  time.sleep(0.2)
 return None
def one(p):
 j=get(f'https://data.rcsb.org/rest/v1/core/entry/{p}')
 if not j: return (p,None)
 comps=[]
 for eid in j.get('rcsb_entry_container_identifiers',{}).get('non_polymer_entity_ids',[]):
  e=get(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{p}/{eid}')
  if e: comps.append(e.get('rcsb_nonpolymer_entity_container_identifiers',{}).get('nonpolymer_comp_id'))
 return (p,{'title':j['struct']['title'],'method':j.get('exptl',[{}])[0].get('method'),'resolution':j.get('rcsb_entry_info',{}).get('resolution_combined'),'entity_ids':j.get('rcsb_entry_container_identifiers',{}).get('non_polymer_entity_ids',[]),'comps':comps,'pubmed':j.get('rcsb_entry_container_identifiers',{}).get('pubmed_id')})
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
 out=dict(ex.map(one,ids))
pathlib.Path('/app/analysis/tables/pdb_inventory.json').write_text(json.dumps(out,indent=2))
for p,j in out.items():
 if j: print(p,j['resolution'],j['method'],','.join(j['comps']),'|',j['title'][:130])

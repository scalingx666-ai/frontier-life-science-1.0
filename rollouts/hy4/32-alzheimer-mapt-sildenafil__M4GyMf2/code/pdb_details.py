import requests, json, concurrent.futures, time
ids=set(json.load(open('/app/data/meta/pdb_search.json'))['sildenafil'])|set(json.load(open('/app/data/meta/pdb_search.json'))['tau_desc'])
print('entries',len(ids))
def fetch(pdb):
    u=f'https://data.rcsb.org/rest/v1/core/entry/{pdb}'
    for i in range(3):
        try:
            r=requests.get(u,timeout=40)
            if r.status_code==200: return pdb,r.json()
        except Exception as e: pass
        time.sleep(1)
    return pdb,None
out={}
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
    for pdb,d in ex.map(fetch, sorted(ids)):
        if d: out[pdb]=d
print('fetched',len(out))
json.dump(out,open('/app/data/meta/pdb_entries.json','w'))
keys=['struct.title','exptl.method','rcsb_entry_info.resolution_combined','rcsb_entry_container_identifiers.non_polymer_entity_ids','rcsb_entry_container_identifiers.polymer_entity_ids','rcsb_accession_info.deposit_date']
for pdb in sorted(json.load(open('/app/data/meta/pdb_search.json'))['sildenafil']):
    d=out.get(pdb,{})
    def get(k):
        x=d
        for p in k.split('.'):
            x=x.get(p,{}) if isinstance(x,dict) else {}
        return x
    print(pdb,'|',str(get('struct.title'))[:110],'|',get('exptl.method'),'|',get('rcsb_entry_container_identifiers.non_polymer_entity_ids'))

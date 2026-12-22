import requests, json, concurrent.futures, time, collections
E=json.load(open('/app/data/meta/pdb_data.json')) if False else json.load(open('/app/data/meta/pdb_entries.json'))
S=set(json.load(open('/app/data/meta/pdb_search.json'))['sildenafil'])
T=set(json.load(open('/app/data/meta/pdb_search.json'))['tau_desc'])
pairs=[]
for pdb,d in E.items():
    for e in d.get('rcsb_entry_container_identifiers',{}).get('non_polymer_entity_ids',[]) or []:
        pairs.append((pdb,e))
print('nonpolymer entities',len(pairs))
def fetch(pe):
    pdb,e=pe
    u=f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pdb}/{e}'
    for i in range(3):
        try:
            r=requests.get(u,timeout=40)
            if r.status_code==200: return pe,r.json()
        except Exception: pass
        time.sleep(1)
    return pe,None
out={}
with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
    for pe,d in ex.map(fetch,pairs):
        if d: out[pe[0]+'_'+pe[1]]=d
json.dump(out,open('/app/data/meta/pdb_nonpolymer.json','w'))
print('fetched',len(out))
def comp(d): return (d.get('pdbx_entity_nonpoly') or {}).get('comp_id')
c_s=collections.Counter(); c_t=collections.Counter()
for k,d in out.items():
    cid=comp(d)
    if k.split('_')[0] in S: c_s[cid]+=1
    if k.split('_')[0] in T: c_t[cid]+=1
print('SILDENAFIL-ENTRY COMPS',dict(c_s))
print('TAU-ENTRY COMPS top',c_t.most_common(40))
print('overlap entries sildenafil x tau:',sorted(S&T))

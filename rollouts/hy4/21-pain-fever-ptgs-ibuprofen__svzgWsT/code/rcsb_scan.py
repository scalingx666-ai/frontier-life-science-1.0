import json, requests, concurrent.futures, time
S=requests.Session()
ids=[x['identifier'] for x in json.load(open('/app/data/raw/rcsb_ibuprofen_entries.json'))['result_set']]
def get(u):
    for _ in range(3):
        try:
            r=S.get(u,timeout=25)
            if r.ok: return r.json()
        except Exception as e: pass
        time.sleep(1)
    return {}
def entry(i):
    d=get(f'https://data.rcsb.org/rest/v1/core/entry/{i}')
    out={'id':i,'title':d.get('struct',{}).get('title'),'res':(d.get('rcsb_entry_info',{}) or {}).get('resolution_combined'),
         'method':(d.get('exptl',[{}]) or [{}])[0].get('method'),
         'npe':(d.get('rcsb_entry_container_identifiers',{}) or {}).get('non_polymer_entity_ids',[]),
         'pe':(d.get('rcsb_entry_container_identifiers',{}) or {}).get('polymer_entity_ids',[]),
         'affinity':d.get('rcsb_binding_affinity')}
    chems=[]
    for n in out['npe']:
        e=get(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{i}/{n}')
        cid=(e.get('pdbx_entity_nonpoly',{}) or {}).get('comp_id')
        name=(e.get('rcsb_nonpolymer_entity',{}) or {}).get('pdbx_description')
        chems.append((n,cid,name))
    out['chems']=chems
    polys=[]
    for p in out['pe']:
        e=get(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{i}/{p}')
        polys.append((p, (e.get('rcsb_polymer_entity',{}) or {}).get('pdbx_description'),
                      (e.get('rcsb_polymer_entity_container_identifiers',{}) or {}).get('uniprot_ids')))
    out['polys']=polys
    return out
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
    res=list(ex.map(entry,ids))
json.dump(res,open('/app/analysis/tables/rcsb_ibuprofen_entries_annotated.json','w'),indent=1)
for r in res:
    c=','.join(f"{x[1]}:{x[2]}" for x in r['chems'])
    p=';'.join(f"{x[1]}({x[2]})" for x in r['polys'])
    print(f"{r['id']:5s} {str(r['res']):12s} {str(r['title'])[:70]:70s} | {c[:100]:100s} | {p[:110]}")

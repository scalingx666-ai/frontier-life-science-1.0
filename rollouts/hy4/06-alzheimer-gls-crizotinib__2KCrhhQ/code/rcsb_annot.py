import json,urllib.request,time
ids=json.load(open('gls_pdb_ids.json'))
def get(url):
    for i in range(3):
        try: return json.load(urllib.request.urlopen(url,timeout=30))
        except Exception as e:
            if '404' in str(e): return None
            time.sleep(1)
    return None
rows=[]
for p in ids:
    e=get(f'https://data.rcsb.org/rest/v1/core/entry/{p}')
    if not e: continue
    title=e['struct']['title']
    neids=e.get('rcsb_entry_container_identifiers',{}).get('non_polymer_entity_ids',[])
    ligs=[]
    for i in neids:
        ne=get(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{p}/{i}')
        if ne: ligs.append((ne['pdbx_entity_nonpoly']['comp_id'],ne.get('rcsb_nonpolymer_entity',{}).get('pdbx_description','')))
    rows.append((p,title,ligs))
    print(p,'|',title[:75],'|',','.join(f'{a}' for a,b in ligs),flush=True)
json.dump(rows,open('gls_pdb_annot.json','w'))

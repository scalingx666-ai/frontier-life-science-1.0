import requests, json, concurrent.futures, sys
ids=sys.argv[1:]
S=requests.Session()
def get(url):
    try:
        r=S.get(url,timeout=30); return r.json() if r.ok else {'error':r.status_code}
    except Exception as e: return {'error':str(e)}
def one(eid):
    e=get(f'https://data.rcsb.org/rest/v1/core/entry/{eid}')
    if 'struct' not in e: return {'id':eid,**e}
    d={'id':eid,
       'title':e.get('struct',{}).get('title'),
       'method':e.get('rcsb_entry_info',{}).get('experimental_method'),
       'resolution':e.get('rcsb_entry_info',{}).get('resolution_combined'),
       'deposit':e.get('rcsb_accession_info',{}).get('deposit_date'),
       'polymer_ids':e.get('rcsb_entry_container_identifiers',{}).get('polymer_entity_ids'),
       'nonpolymer_ids':e.get('rcsb_entry_container_identifiers',{}).get('non_polymer_entity_ids'),
       'related':e.get('pdbx_database_related',[])}
    ents=[]
    for pid in d['polymer_ids'] or []:
        p=get(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{eid}/{pid}')
        ents.append({'pid':pid,'descr':p.get('rcsb_polymer_entity',{}).get('pdbx_description'),
                     'uniprot':p.get('rcsb_polymer_entity_container_identifiers',{}).get('uniprot_ids'),
                     'len':p.get('rcsb_polymer_entity',{}).get('formula_weight'),
                     'seq':p.get('entity_poly',{}).get('pdbx_seq_one_letter_code_can')})
    d['polymers']=ents
    comps=[]
    for nid in d['nonpolymer_ids'] or []:
        n=get(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{eid}/{nid}')
        comps.append({'nid':nid,'comp':n.get('pdbx_entity_nonpoly',{}).get('comp_id'),
                      'descr':n.get('rcsb_nonpolymer_entity',{}).get('pdbx_description')})
    d['comps']=comps
    return d
with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
    out=list(ex.map(one,ids))
with open('/app/data/rcsb_meta.json','w') as f: json.dump(out,f,indent=1)
for d in out:
    print('\n',d['id'],d.get('title'),'|',d.get('method'),d.get('resolution'),'|',d.get('deposit'))
    for p in d.get('polymers',[]): print('  polymer',p['pid'],p['descr'],p['uniprot'],'len',p['len'],'seq',str(p['seq'])[:180])
    print('  comps',d.get('comps'))

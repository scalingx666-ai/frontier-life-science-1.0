import requests, json
S='https://search.rcsb.org/rcsbsearch/v2/query'
def q(query,rtype='entry',rows=500):
    b={'query':query,'return_type':rtype,'request_options':{'paginate':{'start':0,'rows':rows}}}
    r=requests.post(S,json=b,timeout=60)
    print('status',r.status_code)
    if r.status_code!=200: print(r.text[:400]); return []
    d=r.json(); print('count',d['total_count'])
    return [x['identifier'] for x in d['result_set']]
def attr(a,op,v): return {'type':'terminal','service':'text','parameters':{'attribute':a,'operator':op,'value':v}}
def ft(v): return {'type':'terminal','service':'full_text','parameters':{'value':v}}
via=q(attr('rcsb_nonpolymer_entity.pdbx_entity_nonpoly.comp_id','exact_match','VIA'))
print('VIA entries',via)
adtau=q({'type':'group','logical_operator':'and','nodes':[ft('Alzheimer'),attr('rcsb_polymer_entity.pdbx_description','contains_phrase','tau')]})
print('Alzheimer+tau count',len(adtau))
json.dump({'via':via,'ad_tau':adtau},open('/app/data/meta/pdb_adtau.json','w'),indent=1)
E=json.load(open('/app/data/meta/pdb_entries.json'))
for p in adtau:
    d=E.get(p)
    if d is None:
        try: d=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{p}',timeout=30).json()
        except: d={}
    print(p,'|',str((d.get('struct') or {}).get('title'))[:120],'|',(d.get('rcsb_entry_info') or {}).get('experimental_method'))

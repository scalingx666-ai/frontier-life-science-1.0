import requests, json
URL='https://search.rcsb.org/rcsbsearch/v2/query'
def search(q, rt='entry', rows=500):
    r=requests.post(URL,json={'query':q,'return_type':rt,'request_options':{'paginate':{'start':0,'rows':rows}}},timeout=60)
    d=r.json()
    if 'total_count' not in d: print('ERR',d); return []
    print('count',d['total_count'])
    return [x['identifier'] for x in d['result_set']]
def term(attr,value,op='exact_match'):
    return {'type':'terminal','service':'text','parameters':{'attribute':attr,'operator':op,'value':value}}
q={'type':'group','logical_operator':'and','nodes':[
 term('rcsb_polymer_entity_container_identifiers.uniprot_ids','P02766'),
 {'type':'terminal','service':'text','parameters':{'attribute':'exptl.method','operator':'exact_match','value':'X-RAY DIFFRACTION'}},
 {'type':'terminal','service':'text','parameters':{'attribute':'rcsb_entry_info.deposited_nonpolymer_entity_instance_count','operator':'equals','value':0}},
 {'type':'terminal','service':'text','parameters':{'attribute':'rcsb_entry_info.resolution_combined','operator':'less_or_equal','value':2.2}}]}
ids=search(q)
print('apo ids',ids)
json.dump(ids,open('/app/data/apo_ttr_entries.json','w'))

import json,urllib.request

def search(q,rt='entry',rows=100):
    data=json.dumps({'query':q,'return_type':rt,'request_options':{'paginate':{'start':0,'rows':rows}}}).encode()
    req=urllib.request.Request('https://search.rcsb.org/rcsbsearch/v2/query',data=data,headers={'Content-Type':'application/json'})
    return json.load(urllib.request.urlopen(req,timeout=60))

def term(attr,op,val): return {'type':'terminal','service':'text','parameters':{'attribute':attr,'operator':op,'value':val}}

q={'type':'group','logical_operator':'and','nodes':[
 term('rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession','exact_match','O94925'),
 term('rcsb_polymer_entity.pdbx_description','contains_phrase','glutaminase')]}
r=search(q); print('human GLS entries',r['total_count']); ids=[x['identifier'] for x in r['result_set']]; print(' '.join(ids))
open('gls_pdb_ids.json','w').write(json.dumps(ids))

import requests, json, time
S='https://search.rcsb.org/rcsbsearch/v2/query'
def q(query, rtype='entry', select=None):
    body={'query':query,'return_type':rtype,'request_options':{'paginate':{'start':0,'rows':500}}}
    r=requests.post(S,json=body,timeout=60)
    if r.status_code!=200: print('ERR',r.status_code,r.text[:300]); return []
    d=r.json(); print('count',d['total_count'])
    return [x['identifier'] for x in d['result_set']]
def fulltext(v): return {'type':'terminal','service':'full_text','parameters':{'value':v}}
def attr(a,op,v): return {'type':'terminal','service':'text','parameters':{'attribute':a,'operator':op,'value':v}}
sil=q(fulltext('sildenafil'),'entry')
print('SILDENAFIL ENTRIES',sil)
# structures with MAPT / tau protein
tau=q(attr('rcsb_polymer_entity.pdbx_description','contains_phrase','tau'),'entry')
print('TAU DESC ENTRIES',len(tau),tau[:40])
mapt=q(attr('rcsb_polymer_entity.rcsb_uniprot_accession','exact_match','P10636'),'entry')
print('MAPT UNIPROT ENTRIES',len(mapt),mapt[:60])
json.dump({'sildenafil':sil,'tau_desc':tau,'mapt':mapt},open('/app/data/meta/pdb_search.json','w'),indent=1)

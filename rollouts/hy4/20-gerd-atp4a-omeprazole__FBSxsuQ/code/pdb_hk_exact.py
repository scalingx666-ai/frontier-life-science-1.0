import requests,json
url='https://search.rcsb.org/rcsbsearch/v2/query'
q={'query':{'type':'terminal','service':'text','parameters':{'attribute':'rcsb_polymer_entity.pdbx_description','operator':'exact_match','value':'Potassium-transporting ATPase alpha chain 1'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':500},'sort':[{'sort_by':'rcsb_accession_info.initial_release_date','direction':'desc'}]}}
r=requests.post(url,json=q,timeout=30)
print(r.status_code,r.text[:100])
d=r.json(); print('total',d['total_count']); ids=[x['identifier'] for x in d['result_set']]
open('/app/analysis/tables/pdb_hk_entries.txt','w').write('\n'.join(ids))
print(ids)

import requests,json
seq=''.join(open('/app/data/raw/P19156.fasta').read().splitlines()[1:])
url='https://search.rcsb.org/rcsbsearch/v2/query'
q={'query':{'type':'terminal','service':'sequence','parameters':{'evalue_cutoff':1,'identity_cutoff':0.7,'sequence_type':'protein','value':seq}},'return_type':'polymer_entity','request_options':{'paginate':{'start':0,'rows':500}}}
r=requests.post(url,json=q,timeout=60)
print(r.status_code)
d=r.json(); print('total',d.get('total_count')); ids=[x['identifier'] for x in d.get('result_set',[])]
open('/app/analysis/tables/pdb_atp4a_homologs.txt','w').write('\n'.join(ids)); print(ids[:200])

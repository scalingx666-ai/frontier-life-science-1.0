import requests, json
url='https://search.rcsb.org/rcsbsearch/v2/query'
queries={
 'fulltext_omeprazole': {'query':{'type':'terminal','service':'full_text','parameters':{'value':'omeprazole'}},'return_type':'polymer_entity','request_options':{'paginate':{'start':0,'rows':100}}},
 'chemcomp_omeprazole': {'query':{'type':'terminal','service':'chemical','parameters':{'value':'omeprazole','type':'descriptor'}},'return_type':'non_polymer_entity','request_options':{'paginate':{'start':0,'rows':100}}},
 'uniprot_ATP4A': {'query':{'type':'terminal','service':'text','parameters':{'attribute':'rcsb_polymer_entity.pdbx_description','operator':'contains_phrase','value':'gastric H+,K+-ATPase'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}},
}
for name,q in queries.items():
 try:
  r=requests.post(url,json=q,timeout=30)
  print(name, r.status_code, r.text[:3000])
 except Exception as e: print(name,e)

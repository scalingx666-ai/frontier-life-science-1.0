import requests,json
url='https://search.rcsb.org/rcsbsearch/v2/query'
vals=['gastric H,K-ATPase','gastric H+,K+-ATPase','H+/K+-ATPase','potassium-transporting ATPase','ATP4A','proton pump']
attrs=['rcsb_polymer_entity.pdbx_description','struct.title','rcsb_entry_info.deposited_polymer_entity_instance_count','rcsb_polymer_entity.rcsb_macromolecular_names_combined.name']
for val in vals[:4]:
 for attr in attrs[:2]:
  q={'query':{'type':'terminal','service':'text','parameters':{'attribute':attr,'operator':'contains_words','value':val}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}}
  r=requests.post(url,json=q,timeout=30)
  print(val,attr,r.status_code,(json.loads(r.text).get('total_count') if r.status_code==200 else ''),[x['identifier'] for x in json.loads(r.text).get('result_set',[])] if r.status_code==200 else r.text[:200])

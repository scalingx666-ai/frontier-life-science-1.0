import requests,json
url='https://search.rcsb.org/rcsbsearch/v2/query'
for acc in ['P19156','P20648','P51164']:
 for attr in ['rcsb_polymer_entity_container_identifiers.uniprot_ids','rcsb_polymer_entity.rcsb_uniprot_accession']:
  q={'query':{'type':'terminal','service':'text','parameters':{'attribute':attr,'operator':'exact_match','value':acc}},'return_type':'polymer_entity','request_options':{'paginate':{'start':0,'rows':100}}}
  r=requests.post(url,json=q,timeout=30)
  print(acc,attr,r.status_code,r.text[:1500])

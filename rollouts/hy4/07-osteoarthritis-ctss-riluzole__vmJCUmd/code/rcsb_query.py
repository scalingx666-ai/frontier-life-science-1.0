import requests, json
url='https://search.rcsb.org/rcsbsearch/v2/query'
q={
 "query":{"type":"terminal","service":"text","parameters":{"attribute":"rcsb_polymer_entity.pdbx_mutation","negation":False}},"return_type":"entry"
} if False else {
 "query":{"type":"terminal","service":"text","parameters":{"attribute":"rcsb_polymer_entity.rcsb_uniprot_accession","operator":"exact_match","value":"P25774"}},
 "return_type":"polymer_entity",
 "request_options":{"paginate":{"start":0,"rows":500},"results_content_type":["experimental"]}
}
r=requests.post(url,json=q); print(r.status_code, r.text[:300] if r.status_code!=200 else '')
j=r.json(); print('hits',j.get('total_count')); ids=[x['identifier'] for x in j['result_set']]
open('/app/analysis/ctss_polymer_entities.json','w').write(json.dumps(ids,indent=1))
for ident in ids:
    pdb=ident.split('_')[0]
    d=requests.get(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb}/{ident.split("_")[1]}').json()
    desc=d.get('rcsb_polymer_entity',{}).get('pdbx_description')
    print(ident,repr(desc),d.get('entity_poly',{}).get('pdbx_seq_one_letter_code_can','')[:80])

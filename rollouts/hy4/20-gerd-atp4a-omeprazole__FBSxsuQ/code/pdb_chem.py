import requests,json
url='https://search.rcsb.org/rcsbsearch/v2/query'
params=[
 {'value':'SUBDBMMJDZJVOS-UHFFFAOYSA-N','type':'descriptor','descriptor_type':'InChIKey','match_type':'graph-exact'},
 {'value':'SUBDBMMJDZJVOS-UHFFFAOYSA-N','type':'descriptor','descriptor_type':'InChIKey'},
 {'value':'CC1=CN=C(C(=C1OC)C)CS(=O)C2=NC3=C(N2)C=C(C=C3)OC','type':'descriptor','descriptor_type':'SMILES','match_type':'graph-exact'},
 {'value':'omeprazole','type':'descriptor'},
]
for p in params:
 q={'query':{'type':'terminal','service':'chemical','parameters':p},'return_type':'non_polymer_entity','request_options':{'paginate':{'start':0,'rows':100}}}
 r=requests.post(url,json=q,timeout=30)
 print(p, r.status_code, r.text[:1000])

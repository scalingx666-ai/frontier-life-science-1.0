import requests,json
url='https://search.rcsb.org/rcsbsearch/v2/query'
# exact chemical graph
q={'query':{'type':'terminal','service':'chemical','parameters':{'value':'CC1=CN=C(C(=C1OC)C)CS(=O)C2=NC3=C(N2)C=C(C=C3)OC','type':'descriptor','descriptor_type':'SMILES','match_type':'graph-exact'}},'return_type':'non_polymer_entity','request_options':{'paginate':{'start':0,'rows':100}}}
r=requests.post(url,json=q,timeout=30)
print('exact omeprazole graph search status',r.status_code,'body',repr(r.text))
# fulltext result set
q={'query':{'type':'terminal','service':'full_text','parameters':{'value':'omeprazole'}},'return_type':'polymer_entity','request_options':{'paginate':{'start':0,'rows':500}}}
d=requests.post(url,json=q,timeout=30).json()
full={x['identifier'].split('_')[0] for x in d['result_set']}
seq={x.split('_')[0] for x in open('/app/analysis/tables/pdb_atp4a_homologs.txt').read().split()}
print('fulltext omeprazole entries',len(full),'ATP4A homolog structures',len(seq),'intersection',sorted(full&seq))
# ligand names in ATP4A homolog structures that contain sulfur
ligs=set()
for pdb in seq:
 e=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{pdb}',timeout=20).json()
 for ne in e.get('rcsb_entry_container_identifiers',{}).get('non_polymer_entity_ids',[]):
  n=requests.get(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pdb}/{ne}',timeout=20).json()
  ligs.add(n.get('pdbx_entity_nonpoly',{}).get('comp_id'))
print('ligand component IDs among ATP4A homolog structures',sorted(ligs))

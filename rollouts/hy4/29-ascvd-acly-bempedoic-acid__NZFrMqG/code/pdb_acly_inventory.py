import requests,pandas as pd
u='https://search.rcsb.org/rcsbsearch/v2/query'
q={"query":{"type":"terminal","service":"text","parameters":{"attribute":"rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession","operator":"exact_match","value":"P53396"}},"return_type":"entry","request_options":{"paginate":{"start":0,"rows":100}}}
ids=[x['identifier'] for x in requests.post(u,json=q).json()['result_set']]
rows=[]
for eid in ids:
 d=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{eid}').json()
 comps=[]
 for ne in d.get('rcsb_entry_container_identifiers',{}).get('non_polymer_entity_ids',[]):
  x=requests.get(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{eid}/{ne}').json()
  comps.append(x.get('pdbx_entity_nonpoly',{}).get('comp_id'))
 rows.append((eid,d.get('struct',{}).get('title','')[:90],d.get('exptl',[{}])[0].get('method'),d.get('rcsb_entry_info',{}).get('resolution_combined'),','.join(comps)))
x=pd.DataFrame(rows,columns=['pdb','title','method','resolution','ligands']);x.to_csv('/app/analysis/RCSB_ACLY_entries.tsv',sep='\t',index=False)
print('entries',len(x),'contains A1JTY',x.ligands.str.contains('A1JTY').sum(),'contains W1K',x.ligands.str.contains('W1K').sum(),'contains LBG',x.ligands.str.contains('LBG').sum(),'contains COA',x.ligands.str.contains('COA').sum())
print(x[x.ligands.str.contains('W1K|LBG|A1JTY|COA')].to_string(index=False))

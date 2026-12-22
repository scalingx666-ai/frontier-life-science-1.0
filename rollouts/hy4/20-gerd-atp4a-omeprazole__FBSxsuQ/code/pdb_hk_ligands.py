import requests,json
ids=[x.split('_')[0] for x in open('/app/analysis/tables/pdb_atp4a_homologs.txt').read().split()]
for pdb in ids:
 d=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{pdb}',timeout=20).json()
 title=d['struct']['title']; date=d['rcsb_accession_info']['initial_release_date'][:10]
 lig=[]
 for ne in d.get('rcsb_entry_container_identifiers',{}).get('non_polymer_entity_ids',[]):
  c=requests.get(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pdb}/{ne}',timeout=20).json()
  lig.append(c.get('pdbx_entity_nonpoly',{}).get('comp_id'))
 print(pdb,date,'|',title,'|',','.join(lig))

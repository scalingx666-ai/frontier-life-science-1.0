import requests,json,time
ids=json.load(open('human_NOS2_pdb_ids.json'))
rows=[]
for pdb in ids:
 e=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{pdb}',timeout=30).json()
 title=e['struct']['title']
 for ent in e['rcsb_entry_container_identifiers'].get('non_polymer_entity_ids',[]):
  n=requests.get(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pdb}/{ent}',timeout=30).json()
  comp=n.get('pdbx_entity_nonpoly',{}).get('comp_id')
  c=requests.get(f'https://data.rcsb.org/rest/v1/core/chemcomp/{comp}',timeout=30).json()
  desc=c.get('rcsb_chem_comp_descriptor',{})
  rows.append({'pdb':pdb,'title':title,'entity':ent,'comp':comp,'name':c['chem_comp']['name'],'formula':c['chem_comp']['formula'],'smiles':desc.get('SMILES_stereo') or desc.get('SMILES'),'inchikey':desc.get('InChIKey')})
 print(pdb,title,len([r for r in rows if r['pdb']==pdb]),[r['comp'] for r in rows if r['pdb']==pdb])
json.dump(rows,open('human_NOS2_pdb_ligands.json','w'),indent=1)

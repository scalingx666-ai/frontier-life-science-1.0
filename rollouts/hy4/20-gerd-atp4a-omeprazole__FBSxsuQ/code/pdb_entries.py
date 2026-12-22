import requests,json
ids=['6BEC','5IGJ','6U18','5IGW','6A37','1W3R','4KEW','4KEY','1J5A','4CP3','6ZO9','4O4P','2A68','8DME','8DMG','7F0D']
for pdb in ids:
 r=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{pdb}',timeout=20)
 if r.status_code!=200: print(pdb,r.status_code);continue
 d=r.json()
 title=d['struct']['title']
 meth=d.get('exptl',[{}])[0].get('method','')
 print('\n',pdb,meth,title)
 try:
  for ne in d['rcsb_entry_info'].get('nonpolymer_entity_ids',[]):
   c=requests.get(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pdb}/{ne}',timeout=20).json()
   cid=c.get('pdbx_entity_nonpoly',{}).get('comp_id')
   print(' ligand',ne,cid,c.get('rcsb_nonpolymer_entity',{}).get('pdbx_description'))
 except Exception as e: print('ERR',e)

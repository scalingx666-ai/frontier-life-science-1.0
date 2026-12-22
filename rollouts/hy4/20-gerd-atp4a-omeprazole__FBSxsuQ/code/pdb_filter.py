import requests,json
ids='3IXZ 5Y0B 2XZB 2YN9 7X20 1IWF 4UX1 4UX2 7X21 1IWC 7X22 7X23 7X24 6JXH 8WA5 8D3X 7ET1 8BXG 1Q3I 1HLG 7E20 4XE5 9ROI 8BY2 7DDH 7DDI 7DDK 7DDL 7QTV 7WYS 7WYT 8D3U 8JBK 4B5R 2JO1 2MKV 4HQJ 7DDF 8D3V 8D3Y 8JBL 8JBM 9ROD 9ROE 9RON 9ROP 9ROQ 2O98 7Y45 8JFZ 9RO9 9ROA 9ROJ 9ROL 9ROM 9ROO 9VJ2 5YLU 5YLV 7W47 7W49 9VVO 2RPW 7UW9 7UWA 7UWC 7UWD 4RES 4RET 8D3W 9ROK 9VIY 5Z08 6BDD 6JXI 6JXJ 7W48 7W4A 7E1Z 7WYU 3K5B 1K8Q 6JXK 7EFL 7RA3 8IJV 8IJW 8IJX 8JMN 8TEO 9OEX 3WGU 3WGV 7WYW 8ZYJ 9ROH 7UZG 7UZI 6BDE 1MO7'.split()
hits=[]
for pdb in ids:
 try:
  d=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{pdb}',timeout=10).json()
  t=d['struct']['title']
  desc=' '.join(str(x.get('rcsb_polymer_entity',{}).get('pdbx_description','')) for x in [requests.get(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb}/1',timeout=10).json()] if isinstance(x,dict))
  if any(w in (t+' '+desc).lower() for w in ['gastric','h,k','h+,k','proton pump','potassium-transporting']):
   lig=[]
   for ne in d['rcsb_entry_info'].get('nonpolymer_entity_ids',[]):
    c=requests.get(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pdb}/{ne}',timeout=10).json()
    lig.append((c.get('pdbx_entity_nonpoly',{}).get('comp_id'),c.get('rcsb_nonpolymer_entity',{}).get('pdbx_description')))
   print(pdb,'|',t,'|',desc,'|',lig)
 except Exception as e: print('ERR',pdb,e)

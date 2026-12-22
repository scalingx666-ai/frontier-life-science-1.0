import gemmi,numpy as np
for pdb in ['4P6G','6YYO','2R9M','1MS6']:
 st=gemmi.read_structure(f'/app/data/pdb/{pdb}.cif'); st.setup_entities(); m=st[0]
 print('\n===',pdb)
 for chain in m:
  cysS=None
  for res in chain:
   if res.name=='CYS' and res.seqid.num==25:
    for a in res:
     if a.name=='SG': cysS=np.array([a.pos.x,a.pos.y,a.pos.z])
  if cysS is None: continue
  ligs=[]
  for res in chain:
   if res.het_flag!='A' and res.name!='HOH':
    c=np.array([[a.pos.x,a.pos.y,a.pos.z] for a in res])
    if len(c): ligs.append((res,c))
  for res,c in ligs:
   dmin=np.linalg.norm(c-cysS,axis=1).min(); dc=np.linalg.norm(c.mean(0)-cysS)
   print(f' chain {chain.name} ligand {res.name} natoms {len(c)} centroid-CysSG {dc:.2f} min-CysSG {dmin:.2f}')
   # protein residues with heavy atom within 6A of ligand
   pocket=[]
   for pr in chain:
    if pr.het_flag=='A':
     pc=np.array([[a.pos.x,a.pos.y,a.pos.z] for a in pr if a.element.name!='H'])
     if len(pc) and np.linalg.norm(pc[:,None,:]-c[None,:,:],axis=2).min()<6.0: pocket.append(f'{pr.name}{pr.seqid.num}')
   print('  <6A residues:',' '.join(pocket))

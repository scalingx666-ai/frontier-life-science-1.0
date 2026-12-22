import gemmi, numpy as np, json, os
pdbdir='/app/data/pdb'
CAT=['CYS','HIS','ASN'] # catalytic residue names
for pdb in ['4P6G','6YYP','6YYO','8RND','2R9M','1MS6','9F2H','5V02']:
 st=gemmi.read_structure(f'{pdbdir}/{pdb}.cif'); st.setup_entities(); m=st[0]
 print('\n===',pdb,'chains',[(c.name,len(c)) for c in m])
 for chain in m:
  poly=chain.get_polymer()
  # find catalytic triad by residue numbers close to 25,164,184 and names
  found=[]
  for res in poly:
   if res.name in CAT and res.seqid.num in [25,164,184]: found.append((res.seqid.num,res.name))
  if found: print(' chain',chain.name,'catalytic-number matches',found,'polymer len',len(poly))
 # nonpolymer ligands as subchains/residues
 ligands=[]
 for chain in m:
  for res in chain:
   if res.het_flag!='A' and res.name not in ('HOH',):
    coords=[]
    for atom in res: coords.append([atom.pos.x,atom.pos.y,atom.pos.z])
    if coords: ligands.append((chain.name,res.seqid.num,res.name,len(coords),np.array(coords).mean(0)))
 # catalytic CYS sulfur
 cysS=None
 for chain in m:
  for res in chain:
   if res.name=='CYS' and res.seqid.num==25:
    for a in res:
     if a.name=='SG': cysS=np.array([a.pos.x,a.pos.y,a.pos.z])
 print(' CYS25 SG',cysS,'ligands',len(ligands))
 if cysS is not None:
  for ch,num,name,natoms,cent in ligands:
   d=np.linalg.norm(cent-cysS)
   if d<20: print(f'  near catalytic Cys: {name} chain {ch} num {num} atoms {natoms} centroid_dist {d:.1f}')
 print(' all ligand codes',sorted(set(x[2] for x in ligands)))

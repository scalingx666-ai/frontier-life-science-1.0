import gemmi, gzip, pandas as pd
from xml.etree import ElementTree as ET
ids=['3BDJ','8J79','1JRP','3AMZ','3NRZ','1FO4']
ligs={'141':'oxypurinol','HPA':'hypoxanthine','URC':'uric acid','EAK':'Mo-cofactor (reduced)','ZXF':'Mo-cofactor','MOS':'dioxothiomolybdenum','MTE':'molybdopterin','FAD':'FAD','SAL':'salicylate'}
rows=[]; contacts=[]
for pdb in ids:
 st=gemmi.read_structure(f'/app/data/raw/{pdb}.cif'); st.setup_entities()
 root=ET.parse(gzip.open(f'/app/data/raw/{pdb.lower()}_validation.xml.gz')).getroot()
 valdict={}
 for e in root.findall('ModelledSubgroup'):
  key=(e.get('model'),e.get('chain'),e.get('resnum'),e.get('resname'))
  valdict[key]={k:e.get(k) for k in ['rscc','rsr','rsrz','owab','avgoccu','EDIAm']}
 atoms=[]
 for model in st:
  for chain in model:
   for res in chain:
    for atom in res: atoms.append((str(model.num),chain.name,res,atom))
 mos=[a for _,_,_,a in atoms if a.element==gemmi.Element('Mo')]
 for am,ac,res,atom in atoms:
  if res.name not in ligs: continue
  key=(am,ac,str(res.seqid.num),res.name)
  v=valdict.get(key,{})
  dmo=min((a.pos.dist(atom.pos) for a in mos),default=None)
  near=[]
  for am2,ac2,r2,a2 in atoms:
   if r2.het_flag=='A' and a2.element.name not in ('H','D') and r2 is not res:
    dd=a2.pos.dist(atom.pos)
    if dd<=4.0: near.append((f'{r2.name}{r2.seqid.num}:{a2.name}',dd))
  rows.append(dict(pdb=pdb,ligand=res.name,label=ligs[res.name],chain=ac,resnum=str(res.seqid.num),atom=atom.name,element=atom.element.name,occupancy=atom.occ,B=atom.b_iso,dist_to_Mo=dmo,**v))
  for name,dd in near: contacts.append(dict(pdb=pdb,ligand=res.name,atom=atom.name,protein_atom=name,distance=dd))
d=pd.DataFrame(rows); c=pd.DataFrame(contacts)
d.to_csv('/app/analysis/tables/pdb_ligand_atoms.tsv',sep='\t',index=False)
c.to_csv('/app/analysis/tables/pdb_ligand_contacts.tsv',sep='\t',index=False)
print('ATOMS',len(d),'CONTACTS',len(c))
for pdb in ids:
 x=d[d.pdb==pdb]; print('\n###',pdb)
 for lig,g in x.groupby('ligand'):
  mo=g.dist_to_Mo.dropna().min(); rscc=g.rscc.dropna().astype(float).mean(); rsr=g.rsr.dropna().astype(float).mean(); occ=g.avgoccu.dropna().astype(float).mean()
  print(lig,ligs[lig],'atoms',len(g),'min_dist_Mo',None if pd.isna(mo) else round(mo,3),'meanRSCC',None if pd.isna(rscc) else round(rscc,3),'meanRSR',None if pd.isna(rsr) else round(rsr,3),'meanocc',None if pd.isna(occ) else round(occ,3))
  cc=c[(c.pdb==pdb)&(c.ligand==lig)]
  if len(cc): print('  residues within 4A:',', '.join(sorted(set(z.split(':')[0] for z in cc.protein_atom))))
 for lig in ['141','HPA','URC']:
  g=x[x.ligand==lig]
  if len(g): print(' ',lig,'validation',g[['chain','resnum','rscc','rsr','rsrz','avgoccu','EDIAm']].drop_duplicates().to_string(index=False))

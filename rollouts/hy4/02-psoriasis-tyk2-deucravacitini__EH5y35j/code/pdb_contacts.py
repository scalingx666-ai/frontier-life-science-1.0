import numpy as np, json, collections
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
p='/app/data/6NZP.cif'
d=MMCIF2Dict(p)
keys=['type_symbol','group_PDB','label_atom_id','label_comp_id','label_asym_id','auth_seq_id','auth_comp_id','auth_asym_id','auth_atom_id','Cartn_x','Cartn_y','Cartn_z','B_iso_or_equiv']
rows=[dict(zip(keys,[d['_atom_site.'+k][i] for k in keys])) for i in range(len(d['_atom_site.id']))]
lig=[r for r in rows if r['label_comp_id']=='LB7' and r['type_symbol']!='H']
prot=[r for r in rows if r['group_PDB']=='ATOM' and r['type_symbol'] not in ('H','D')]
out={}
for chain in ['A','B']:
 L=[r for r in lig if r['auth_asym_id']==chain]
 P=[r for r in prot if r['auth_asym_id']==chain]
 lc=np.array([[float(r[k]) for k in ['Cartn_x','Cartn_y','Cartn_z']] for r in L])
 pc=np.array([[float(r[k]) for k in ['Cartn_x','Cartn_y','Cartn_z']] for r in P])
 dist=np.linalg.norm(lc[:,None,:]-pc[None,:,:],axis=2)
 mind=dist.min(axis=0)
 contacts={}
 for j,r in enumerate(P):
  rid=(r['auth_comp_id'],r['auth_seq_id'])
  contacts.setdefault(rid,[]).append((mind[j],r['auth_atom_id'],L[int(dist[:,j].argmin())]['auth_atom_id']))
 near={k:min(v) for k,v in contacts.items() if min(v)[0]<4.0}
 polar=[]
 for i,l in enumerate(L):
  if l['type_symbol'] not in ('N','O'): continue
  for j,r in enumerate(P):
   if r['type_symbol'] not in ('N','O'): continue
   dd=dist[i,j]
   if dd<3.5: polar.append((round(dd,2),r['auth_comp_id']+r['auth_seq_id'],r['auth_atom_id'],l['auth_atom_id']))
 out[chain]={'ligand_atoms':len(L),'protein_atoms':len(P),'within_4A':len(near),'residues':[(k[0]+k[1],round(v[0],2),v[1],v[2]) for k,v in sorted(near.items(),key=lambda z:int(z[0][1]))],'polar_under_3.5A':sorted(polar),'min_distance':round(float(dist.min()),2),'mean_ligand_B':round(float(np.mean([float(x['B_iso_or_equiv']) for x in L])),2),'mean_protein_B':round(float(np.mean([float(x['B_iso_or_equiv']) for x in P])),2)}
print(json.dumps(out,indent=1))
json.dump(out,open('/app/analysis/6NZP_contacts.json','w'),indent=1)

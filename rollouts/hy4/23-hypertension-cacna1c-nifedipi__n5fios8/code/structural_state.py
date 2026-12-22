#!/usr/bin/env python3
"""Coordinate-only pore/pocket geometry controls for apo and drug-bound Cav structures."""
import json, numpy as np
from pdb_contacts import read_atoms, ligand_instances
from structure_alignment import kabsch

pockets=[1053,1056,1057,1060,1129,1132,1169,1173,1178,1509,1512]  # canonical Q13936 numbering = auth_seq_id in 8WE*
files={'6JP5':'C5U','8WE6':None,'8WE8':'6UB','8HLP':None,'8HMB':'A1AC8'}
def ca(auth_chain,path):
 atoms,xyz=read_atoms(path); out={}
 for i,a in enumerate(atoms):
  if a['group_PDB']=='ATOM' and a['auth_asym_id']==auth_chain and a['auth_atom_id']=='CA' and a['auth_seq_id'].isdigit():
   out[int(a['auth_seq_id'])]=xyz[i]
 return atoms,xyz,out
out={}
for pdb,lig in files.items():
 path=f'/app/data/pdb/{pdb}.cif'; chain={'8HLP':'A','8HMB':'D'}.get(pdb,'A')
 atoms,xyz,ca_dict=ca(chain,path)
 caion=[xyz[i] for i,a in enumerate(atoms) if a['group_PDB']=='HETATM' and a['label_comp_id']=='CA']
 center=np.mean(caion,axis=0) if caion else np.array([0.,0.,0.])
 heavy=[xyz[i] for i,a in enumerate(atoms) if a['group_PDB']=='ATOM' and a['type_symbol'].upper() in {'C','N','O','S'}]
 heavy=np.array(heavy)
 # radius profile relative to Ca-ion center, 1-A z bins
 bins=np.arange(np.floor(center[2])-50,np.ceil(center[2])+50,1.0)
 prof=[]
 for z in bins:
  sel=heavy[np.abs(heavy[:,2]-z)<0.5]
  d=np.sqrt((sel[:,0]-center[0])**2+(sel[:,1]-center[1])**2) if len(sel) else np.array([99])
  prof.append(float(d.min()))
 # intracellular gate: z below selectivity filter (relative coordinate) where radius is minimal
 lower=[(z,r) for z,r in zip(bins-center[2],prof) if -40<z<0]
 out[pdb]={'ligand':lig,'n_protein_atoms':len(xyz),'ca_ion_center':center.tolist(),
           'min_pore_radius_A_in_40A_below_filter':min(r for z,r in lower),
           'z_at_min':min(lower,key=lambda x:x[1])[0],'radius_profile':prof,'z_relative':[float(z-center[2]) for z in bins],
           'pocket_CA':{k:ca_dict[k].tolist() for k in pockets if k in ca_dict}}
# pairwise pocket RMSD after global superposition on all shared CAs
for a,b in [('8WE6','8WE8'),('8HLP','8HMB')]:
 d1=out[a]['pocket_CA']; d2=out[b]['pocket_CA']; shared=sorted(set(d1)&set(d2))
 P=np.array([d1[k] for k in shared]); Q=np.array([d2[k] for k in shared]); R,t=kabsch(P,Q)
 rmsd=float(np.sqrt(((P@R.T+t-Q)**2).sum(1).mean()))
 out[f'{a}_vs_{b}_pocket_CA_rmsd_A']=rmsd
 print(a,b,'shared pocket CAs',len(shared),'RMSD',rmsd)
for p in ['6JP5','8WE6','8WE8','8HLP','8HMB']:
 print(p,'min pore radius below filter',out[p]['min_pore_radius_A_in_40A_below_filter'],'z',out[p]['z_at_min'])
json.dump(out,open('/app/analysis/structural_state.json','w'),indent=2)

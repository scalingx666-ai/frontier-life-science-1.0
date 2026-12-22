#!/usr/bin/env python3
"""Extract ligand instances and protein heavy-atom contacts from mmCIF coordinate files."""
import sys, json, argparse
from collections import defaultdict
import numpy as np
from scipy.spatial import cKDTree
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

FIELDS = ['group_PDB','label_comp_id','label_asym_id','label_seq_id','label_atom_id',
          'auth_asym_id','auth_seq_id','auth_comp_id','auth_atom_id','type_symbol',
          'Cartn_x','Cartn_y','Cartn_z','pdbx_PDB_ins_code','label_entity_id']

def read_atoms(path):
    d = MMCIF2Dict(path)
    cols = {k: d['_atom_site.'+k] for k in FIELDS}
    n = len(cols['Cartn_x'])
    atoms = []
    for i in range(n):
        atoms.append({k: cols[k][i] for k in FIELDS})
    xyz = np.array([[float(a['Cartn_x']),float(a['Cartn_y']),float(a['Cartn_z'])] for a in atoms])
    return atoms, xyz

def ligand_instances(atoms, comp_id):
    groups = defaultdict(list)
    for i,a in enumerate(atoms):
        if a['label_comp_id']==comp_id and a['group_PDB']=='HETATM':
            groups[(a['label_asym_id'],a['auth_asym_id'],a['auth_seq_id'])].append(i)
    return groups

def contacts(atoms, xyz, lig_indices, cutoff=4.5):
    heavy = {'C','N','O','S','P','F','CL','BR','I','SE'}
    lig = [i for i in lig_indices if atoms[i]['type_symbol'].upper() in heavy]
    prot = [j for j,a in enumerate(atoms) if a['group_PDB']=='ATOM' and a['type_symbol'].upper() in heavy]
    tree = cKDTree(xyz[prot])
    pairs = tree.query_ball_point(xyz[lig], cutoff)
    out = defaultdict(lambda: {'mindist':1e9,'pairs':[]})
    for li,idxs in zip(lig,pairs):
        for k in idxs:
            j = prot[k]; dist=float(np.linalg.norm(xyz[li]-xyz[j]))
            key=(atoms[j]['auth_asym_id'],atoms[j]['auth_seq_id'],atoms[j]['auth_comp_id'])
            if dist<out[key]['mindist']: out[key]['mindist']=dist
            out[key]['pairs'].append((atoms[li]['auth_atom_id'],atoms[j]['auth_atom_id'],round(dist,2)))
    return {f'{k[0]}:{k[1]}:{k[2]}': {'mindist':round(v['mindist'],2),'npairs':len(v['pairs'])} for k,v in sorted(out.items(),key=lambda kv:(kv[0][0],int(kv[0][1])))}

if __name__=='__main__':
    ap=argparse.ArgumentParser(); ap.add_argument('cif'); ap.add_argument('comp_id'); ap.add_argument('--cutoff',type=float,default=4.5); a=ap.parse_args()
    atoms,xyz=read_atoms(a.cif)
    lig=ligand_instances(atoms,a.comp_id)
    res={'file':a.cif,'comp_id':a.comp_id,'cutoff':a.cutoff,'natoms':len(atoms),'instances':[]}
    for key,idx in lig.items():
        res['instances'].append({'chain':key,'nheavyatoms':sum(atoms[i]['type_symbol'].upper()!='H' for i in idx),
                                 'contacts':contacts(atoms,xyz,idx,a.cutoff)})
    print(json.dumps(res,indent=2))

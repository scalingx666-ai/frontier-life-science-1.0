#!/usr/bin/env python3
"""Align Cav1.1 and Cav1.2 pore-subunit sequences and compare DHP pocket geometry."""
import json, numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Align import PairwiseAligner, substitution_matrices
from pdb_contacts import read_atoms, ligand_instances, contacts

def entity_sequence(path, entity_id='1'):
    d=MMCIF2Dict(path)
    ids=d.get('_entity_poly.entity_id',[])
    seqs=d.get('_entity_poly.pdbx_seq_one_letter_code_can',[])
    if not isinstance(ids,list): ids=[ids]; seqs=[seqs]
    for i,s in zip(ids,seqs):
        if str(i)==entity_id: return str(s).replace('\n','').replace(' ','')
    raise KeyError(entity_id)

def ca_dict(path,auth_chain='A'):
    atoms,xyz=read_atoms(path)
    out={}
    for i,a in enumerate(atoms):
        if a['group_PDB']=='ATOM' and a['auth_asym_id']==auth_chain and a['auth_atom_id']=='CA' and a['label_seq_id'] not in ('.','?'):
            out[int(a['label_seq_id'])]={'xyz':xyz[i],'auth':int(a['auth_seq_id']),'res':a['auth_comp_id']}
    return out

def align(s1,s2):
    a=PairwiseAligner(); a.mode='global'; a.substitution_matrix=substitution_matrices.load('BLOSUM62')
    a.open_gap_score=-10; a.extend_gap_score=-0.5
    aln=a.align(s1,s2)[0]
    # aligned blocks: [(start1,end1),(start2,end2)]
    blocks=aln.aligned
    map12={}; ident=0; aligned=0
    for (b1,e1),(b2,e2) in zip(blocks[0],blocks[1]):
        for off in range(e1-b1):
            p1=b1+off; p2=b2+off
            map12[p1+1]=p2+1
            aligned+=1
            if s1[p1]==s2[p2]: ident+=1
    return aln,map12,ident,aligned

def kabsch(P,Q):
    # returns rotation/translation mapping P -> Q
    pc=P.mean(0); qc=Q.mean(0)
    H=(P-pc).T@(Q-qc)
    U,S,Vt=np.linalg.svd(H)
    d=np.sign(np.linalg.det(Vt.T@U.T))
    D=np.diag([1,1,d]); R=Vt.T@D@U.T
    t=qc-R@pc
    return R,t

if __name__=='__main__':
    p1='/app/data/pdb/6JP5.cif'; p2='/app/data/pdb/8WE8.cif'; p3='/app/data/pdb/8HMB.cif'
    s1=entity_sequence(p1); s2=entity_sequence(p2); s3=entity_sequence(p3)
    aln,map12,ident,naligned=align(s1,s2)
    c1=ca_dict(p1); c2=ca_dict(p2); c3=ca_dict(p3)
    atoms1,xyz1=read_atoms(p1); atoms2,xyz2=read_atoms(p2)
    lig1=list(ligand_instances(atoms1,'C5U').values())[0]
    lig2=list(ligand_instances(atoms2,'6UB').values())[0]
    pocket1=contacts(atoms1,xyz1,lig1,4.0)
    # map contact auth numbers to label seq ids via CA records
    auth_to_label={v['auth']:k for k,v in c1.items()}
    pairs=[]; mapped=[]
    for key,val in pocket1.items():
        ch,auth,res=key.split(':'); auth=int(auth)
        if auth not in auth_to_label: continue
        l1=auth_to_label[auth]
        if l1 not in map12: continue
        l2=map12[l1]
        if l2 not in c2: continue
        r1=s1[l1-1]; r2=s2[l2-1]
        pairs.append({'cav11_auth':auth,'cav11_label':int(l1),'cav11_aa':r1,'cav12_label':int(l2),'cav12_auth':int(c2[l2]['auth']),'cav12_aa':r2,'same':bool(r1==r2),'mindist_nif':val['mindist']})
        mapped.append((l1,l2))
    P=np.array([c1[a]['xyz'] for a,b in mapped]); Q=np.array([c2[b]['xyz'] for a,b in mapped])
    R,t=kabsch(P,Q); rmsd=np.sqrt(((P@R.T+t-Q)**2).sum(1).mean())
    ligheavy=[i for i in lig1 if atoms1[i]['type_symbol']!='H']; lig2heavy=[i for i in lig2 if atoms2[i]['type_symbol']!='H']
    A=xyz1[ligheavy]@R.T+t; B=xyz2[lig2heavy]
    from scipy.spatial.distance import cdist
    D=cdist(A,B)
    out={'cav11_seq_len':len(s1),'cav12_seq_len':len(s2),'alignment_score':aln.score,
         'aligned_positions':naligned,'identical_positions':ident,'global_identity_fraction':ident/naligned,
         'contacts_cav11_4A':len(pocket1),'mapped_pocket_pairs':len(pairs),'identical_pocket_residues':sum(x['same'] for x in pairs),
         'pocket_pair_details':pairs,'pocket_CA_rmsd_after_Kabsch_A':float(rmsd),
         'nifedipine_amlodipine_after_pocket_superposition':{
            'centroid_distance_A':float(np.linalg.norm(A.mean(0)-B.mean(0))),
            'min_heavy_atom_distance_A':float(D.min()),
            'nifedipine_atoms_within_2A_of_amlodipine':int((D.min(1)<2).sum()),
            'nifedipine_atoms_within_3A_of_amlodipine':int((D.min(1)<3).sum()),
            'nifedipine_nheavy':len(A)},
         'cav12_hmb_seq_len':len(s3)}
    print(json.dumps(out,indent=2))
    open('/app/analysis/structure_alignment.json','w').write(json.dumps(out,indent=2))

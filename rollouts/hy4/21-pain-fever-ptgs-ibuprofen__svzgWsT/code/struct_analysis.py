import json, numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio import Align
from rdkit import Chem
from rdkit.Chem import AllChem
from collections import Counter, defaultdict

PDBS=['1EQG','4PH9','4RS0','8ET0']
UNI={'1EQG':'P05979','4PH9':'Q05769','4RS0':'Q05769','8ET0':'Q05769'}
AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V','MSE':'M','UNK':'X'}
def fasta(a):
    s=''.join(x.strip() for x in open(f'/app/data/raw/{a}.fasta').read().splitlines()[1:])
    return s
UNISEQS={k:fasta(v) for k,v in UNI.items()}
HUM={'1':'fasta','2':'fasta'}

def atoms(d):
    keys=['_atom_site.group_PDB','_atom_site.id','_atom_site.type_symbol','_atom_site.label_atom_id','_atom_site.label_alt_id',
          '_atom_site.label_comp_id','_atom_site.label_asym_id','_atom_site.label_entity_id','_atom_site.label_seq_id',
          '_atom_site.pdbx_PDB_ins_code','_atom_site.Cartn_x','_atom_site.Cartn_y','_atom_site.Cartn_z',
          '_atom_site.auth_asym_id','_atom_site.auth_comp_id','_atom_site.auth_seq_id','_atom_site.pdbx_PDB_model_num']
    cols=[d.get(k,['']*len(d['_atom_site.id'])) for k in keys]
    out=[]
    for row in zip(*cols):
        if row[16] not in ('1','') : continue
        if row[4] not in ('.','A','') : continue
        out.append(dict(group=row[0],elem=row[2],atom=row[3],alt=row[4],comp=row[5],lasym=row[6],
                        coord=np.array([float(row[10]),float(row[11]),float(row[12])]),auth_asym=row[13],
                        auth_comp=row[14],auth_seq=row[15]))
    return out

def lig_instances(d):
    m=d['_pdbx_nonpoly_scheme.mon_id']
    return [d['_pdbx_nonpoly_scheme.asym_id'][i] for i,x in enumerate(m) if x=='IBP']

def polymer_seq(d,entity='1'):
    n=len(d['_pdbx_poly_seq_scheme.asym_id'])
    rows=[(d['_pdbx_poly_seq_scheme.asym_id'][i],d['_pdbx_poly_seq_scheme.pdb_seq_num'][i],
           d['_pdbx_poly_seq_scheme.auth_seq_num'][i],d['_pdbx_poly_seq_scheme.mon_id'][i],
           d['_pdbx_poly_seq_scheme.seq_id'][i],d['_pdbx_poly_seq_scheme.entity_id'][i]) for i in range(n)]
    return rows

def align_map(pdbseq,uniseq):
    al=Align.PairwiseAligner(); al.mode='global'; al.open_gap_score=-10; al.extend_gap_score=-0.5
    al.substitution_matrix=Align.substitution_matrices.load('BLOSUM62')
    a=al.align(uniseq,pdbseq)[0]
    # a.aligned: [[[u_start,u_end],[p_start,p_end]],...]
    mapping=[]
    for (us,ue),(ps,pe) in zip(*a.aligned):
        for k in range(ue-us): mapping.append((ps+k,us+k+1))  # pdb seq index (0 based), uniprot position (1 based)
    return dict(mapping),a.score

results={}
for p in PDBS:
    d=MMCIF2Dict(f'/app/data/raw/{p}.cif')
    ats=atoms(d)
    ligs=lig_instances(d)
    # polymer residue numbering -> uniprot positions
    rows=polymer_seq(d)
    chain=ligs[0]
    # find polymer chain that is in same entity as others: use all chains from entity 1
    eid=[r[5] for r in rows if r[0]==[x for x in dict.fromkeys([r0[0] for r0 in rows])][0]][0]
    rr=[r for r in rows if r[5]==eid]
    pdbseq=''.join(AA3.get(r[3],'X') for r in rr)
    mp,score=align_map(pdbseq,UNISEQS[p])
    # map auth_seq (from rr order) -> uniprot position
    seq2uni={r[2]:(mp.get(i),r[3]) for i,r in enumerate(rr) if mp.get(i) is not None}
    prot=[a for a in ats if a['group']=='ATOM' and a['elem']!='H' and a['auth_asym']!='']
    pcoord=np.array([a['coord'] for a in prot])
    rec={'pdb':p,'uniprot':UNI[p],'resolution':d['_refine.ls_d_res_high'][0] if '_refine.ls_d_res_high' in d else None,
         'title':' '.join(d['_struct.title'] if isinstance(d.get('_struct.title'),list) else [str(d.get('_struct.title'))]),
         'n_ligand_copies':len(ligs),'align_score':score,'ligands':[]}
    for lig in ligs:
        la=[a for a in ats if a['auth_comp']=='IBP' and a['lasym']==lig and a['elem']!='H']
        lc=np.array([a['coord'] for a in la])
        dist=np.linalg.norm(lc[:,None,:]-pcoord[None,:,:],axis=2)
        contacts=defaultdict(lambda:{'min':99,'natoms':0,'pairs':0})
        for i,j in zip(*np.where(dist<4.5)):
            key=(prot[j]['auth_asym'],prot[j]['auth_seq'],prot[j]['auth_comp'])
            c=contacts[key]; c['min']=min(c['min'],float(dist[i,j])); c['pairs']+=1
            c['natoms']=len({z[0] for z in zip(*np.where(dist<4.5))})
        cl=[]
        for (ch,seq,comp),c in sorted(contacts.items(),key=lambda z:int(z[0][1])):
            up,three=seq2uni.get(seq,(None,comp))
            cl.append({'chain':ch,'auth_seq':int(seq),'res':AA3.get(comp,comp),'uniprot_pos':up,'min_dist':round(c['min'],2),'pairs':c['pairs']})
        # polar contacts <=3.5 A to N/O
        polar=[]
        for i,a in enumerate(la):
            for j,b in enumerate(prot):
                dd=float(dist[i,j])
                if dd<3.5 and a['elem'] in 'ON' and b['elem'] in 'ON':
                    polar.append((a['atom'],b['auth_comp'],b['auth_seq'],b['atom'],round(dd,2)))
        rec['ligands'].append({'chain':lig,'n_atoms':len(la),'atom_names':[a['atom'] for a in la],
                              'contacts':cl,'polar':sorted(set(polar)),'coords':lc.tolist()})
    results[p]=rec
    print(f"=== {p} res={rec['resolution']} IBP copies={len(ligs)} align_score={score:.0f}")
    for L in rec['ligands']:
        print(' chain',L['chain'],'residues <4.5A:',','.join(f"{c['res']}{c['auth_seq']}(u{c['uniprot_pos']})" for c in L['contacts']))
        print(' polar:',L['polar'])
json.dump(results,open('tables/structure_contacts.json','w'),indent=1,default=lambda o: int(o) if isinstance(o,np.integer) else float(o))

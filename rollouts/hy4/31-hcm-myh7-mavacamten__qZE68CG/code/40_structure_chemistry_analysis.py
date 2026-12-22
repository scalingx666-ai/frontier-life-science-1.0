"""Own analysis of PubChem/RCSB chemical identity and mmCIF coordinates.

Outputs direct-contact geometry, allosteric-site separation, ortholog sequence
controls and ligand-free/omecamtiv structural controls. DrugBank target
annotations, citation titles and curatorial statements are deliberately not used.
"""
from __future__ import annotations
import json, math, re
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.SeqUtils import seq1
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator, DataStructs
from scipy.spatial import cKDTree
from common import DATA, PROOF, write_json

PD=['8QYP','8QYR','8QYQ','8QYU','9GZ1','9GZ2','9YP9','9YR7','9YOP','9YRG','9YP4','9YRH']

def fasta(path):
    lines=(DATA/path).read_text().splitlines()
    return ''.join(x.strip() for x in lines if not x.startswith('>'))

def load_atoms(pdb):
    d=MMCIF2Dict(str(DATA/f'{pdb}.cif'))
    keys=[k for k in d if k.startswith('_atom_site.')]
    df=pd.DataFrame({k.split('.',1)[1]:d[k] for k in keys})
    for col in ['Cartn_x','Cartn_y','Cartn_z']:
        df[col]=pd.to_numeric(df[col],errors='coerce')
    df=df[df['group_PDB'].isin(['ATOM','HETATM']) & (df['type_symbol']!='H') & (df['type_symbol']!='D')].copy()
    df['xyz']=list(df[['Cartn_x','Cartn_y','Cartn_z']].to_numpy(float))
    df['seq_int']=pd.to_numeric(df['label_seq_id'],errors='coerce')
    return df

def entity_alignment(pdb):
    out={}
    for path in DATA.glob(f'entity_{pdb}_*.json'):
        e=json.loads(path.read_text()); entity=path.stem.split('_')[-1]
        for align in e.get('rcsb_polymer_entity_align',[]):
            for segment in align.get('aligned_regions',[]):
                out[(entity,int(segment['entity_beg_seq_id']),int(segment['length']))]={
                    'accession':align['reference_database_accession'],
                    'ref_beg':int(segment['ref_beg_seq_id'])}
    return out

def uniprot_position(pdb,entity,seq_id,alignments):
    for (ent,begin,length),info in alignments.items():
        if ent==entity and begin<=seq_id<begin+length:
            return info['ref_beg']+(seq_id-begin),info['accession']
    return None,None

def ligand_instances(df,comp):
    x=df[(df['label_comp_id']==comp)&(df['group_PDB']=='HETATM')]
    return [g for _,g in x.groupby(['label_asym_id','auth_asym_id','auth_seq_id'],sort=False)]

def protein_contacts(df,lig,cutoff=4.5):
    protein=df[df['group_PDB']=='ATOM']
    xyz=np.array(protein['xyz'].tolist()); tree=cKDTree(xyz)
    lig_xyz=np.array(lig['xyz'].tolist())
    pairs=tree.query_ball_tree(cKDTree(lig_xyz),cutoff)
    residues={}
    atom_pairs=0
    for protein_index,lig_indices in enumerate(pairs):
        if not lig_indices: continue
        atom_pairs+=len(lig_indices)
        prot=protein.iloc[protein_index]
        key=(prot['label_asym_id'],int(prot['seq_int']),prot['label_comp_id'],prot['label_entity_id'])
        distance=min(np.linalg.norm(prot['xyz']-lig.iloc[k]['xyz']) for k in lig_indices)
        residues[key]=min(distance,residues.get(key,1e9))
    return residues,atom_pairs

def min_ligand_distance(df,comp_a,comp_b):
    a=np.array(df[df['label_comp_id']==comp_a]['xyz'].tolist())
    b=np.array(df[df['label_comp_id']==comp_b]['xyz'].tolist())
    if len(a)==0 or len(b)==0:return None
    return float(cKDTree(a).query(b,k=1)[0].min())

def kabsch_rmsd(coords_a,coords_b):
    """RMSD after optimal rigid-body fit; paired Nx3 arrays."""
    center_a=coords_a.mean(0); center_b=coords_b.mean(0)
    aa=coords_a-center_a; bb=coords_b-center_b
    u,_,vt=np.linalg.svd(aa.T@bb)
    d=np.sign(np.linalg.det(u@vt))
    rotation=u@np.diag([1,1,d])@vt
    fitted=aa@rotation+center_b
    return float(np.sqrt(((fitted-coords_b)**2).sum(1).mean())),rotation,center_a,center_b

def ca_maps(df,pdb,limit=800):
    alignments=entity_alignment(pdb)
    ca=df[(df['label_atom_id']=='CA')&(df['group_PDB']=='ATOM')&(df['seq_int']<=limit)]
    chains=defaultdict(dict)
    for _,row in ca.iterrows():
        pos,acc=uniprot_position(pdb,row['label_entity_id'],int(row['seq_int']),alignments)
        if pos is None or acc not in ('P12883','Q9BE39'):continue
        chains[row['label_asym_id']][pos]=row['xyz']
    return dict(chains)

def interhead_contacts(df,pdb,limit=800,cutoff=4.5):
    alignments=entity_alignment(pdb)
    atoms=df[(df['group_PDB']=='ATOM')&(df['seq_int']<=limit)].copy()
    keep=[]
    for _,row in atoms.iterrows():
        pos,acc=uniprot_position(pdb,row['label_entity_id'],int(row['seq_int']),alignments)
        if pos is not None and acc in ('P12883','Q9BE39'):keep.append((row['label_asym_id'],pos,row['xyz']))
    chains=defaultdict(list)
    for chain,pos,xyz in keep:chains[chain].append((pos,xyz))
    names=list(chains)
    residue_pairs=set(); atom_pairs=0
    for i in range(len(names)):
        for j in range(i+1,len(names)):
            a=chains[names[i]];b=chains[names[j]]
            tree=cKDTree([x[1] for x in b]);
            for pos,xyz in a:
                for k in tree.query_ball_point(xyz,cutoff):residue_pairs.add(tuple(sorted([(names[i],pos),(names[j],b[k][0])])))
            atom_pairs+=sum(len(v) for v in cKDTree([x[1] for x in a]).query_ball_tree(tree,cutoff))
    return {'chains':names,'contact_residue_pairs':len(residue_pairs),'contact_atom_pairs':int(atom_pairs)}

def compare_structures(pdb_a,pdb_b):
    a=ca_maps(load_atoms(pdb_a),pdb_a);b=ca_maps(load_atoms(pdb_b),pdb_b)
    if len(a)<2 or len(b)<2:return None
    keys_a=sorted(a);keys_b=sorted(b);best=None
    for perm in [[keys_b[0],keys_b[1]],[keys_b[1],keys_b[0]]]:
        common=sorted(set(a[keys_a[0]])&set(b[perm[0]]))
        if len(common)<50:continue
        c1=np.array([a[keys_a[0]][k] for k in common]);c2=np.array([b[perm[0]][k] for k in common])
        rmsd,rot,ca,cb=kabsch_rmsd(c1,c2)
        # Apply fit from first head to all corresponding CAs in both heads.
        all_a=[];all_b=[]
        for ka,kb in zip(keys_a,perm):
            for pos in sorted(set(a[ka])&set(b[kb])):
                all_a.append(a[ka][pos]);all_b.append(b[kb][pos])
        aa=np.array(all_a);bb=np.array(all_b)
        fitted=(aa-ca)@rot+cb
        global_rmsd=float(np.sqrt(((fitted-bb)**2).sum(1).mean()))
        proposal={'first_head_fit_RMSD':rmsd,'two_head_CA_RMSD':global_rmsd,'paired_CA':len(all_a),'chain_map':dict(zip(keys_a,perm))}
        if best is None or proposal['two_head_CA_RMSD']<best['two_head_CA_RMSD']:best=proposal
    return best

# --- Chemical identity ---
pubchem=json.loads((DATA/'pubchem_117761397_properties.json').read_text())['PropertyTable']['Properties'][0]
ccd=json.loads((DATA/'chemcomp_XB2.json').read_text())
pub_mol=Chem.SDMolSupplier(str(DATA/'pubchem_117761397.sdf'),removeHs=False)[0]
ccd_mol=Chem.SDMolSupplier(str(DATA/'XB2_ideal.sdf'),removeHs=False)[0]
fpgen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
fp1=fpgen.GetFingerprint(Chem.RemoveHs(pub_mol));fp2=fpgen.GetFingerprint(Chem.RemoveHs(ccd_mol))
chemical={
 'pubchem_cid':pubchem['CID'],'pubchem_inchikey':pubchem['InChIKey'],
 'ccd_id':ccd['chem_comp']['id'],'ccd_inchikey':ccd['rcsb_chem_comp_descriptor']['InChIKey'],
 'rdkit_pubchem_inchikey':Chem.MolToInchiKey(Chem.RemoveHs(pub_mol)),
 'rdkit_ccd_inchikey':Chem.MolToInchiKey(Chem.RemoveHs(ccd_mol)),
 'formula_pubchem':pubchem['MolecularFormula'],'formula_ccd':ccd['chem_comp']['formula'],
 'heavy_atoms_pubchem':pub_mol.GetNumHeavyAtoms(),'heavy_atoms_ccd':ccd_mol.GetNumHeavyAtoms(),
 'morgan_tanimoto':float(DataStructs.TanimotoSimilarity(fp1,fp2)),
 'isomeric_smiles_pubchem':Chem.MolToSmiles(Chem.RemoveHs(pub_mol),isomericSmiles=True),
 'isomeric_smiles_ccd':Chem.MolToSmiles(Chem.RemoveHs(ccd_mol),isomericSmiles=True),
 'synonyms_used':[x for x in json.loads((DATA/'pubchem_117761397_synonyms.json').read_text())['InformationList']['Information'][0]['Synonym'] if x in ['Mavacamten','MYK-461','Camzyos']],
}

# --- Ortholog sequence control ---
human,bovine=fasta('P12883.fasta'),fasta('Q9BE39.fasta')
aligner=PairwiseAligner();aligner.mode='global';aligner.substitution_matrix=substitution_matrices.load('BLOSUM62');aligner.open_gap_score=-10;aligner.extend_gap_score=-0.5
alignment=aligner.align(human,bovine)[0];blocks=list(zip(alignment.aligned[0],alignment.aligned[1]))
identical=sum(1 for (h0,h1),(b0,b1) in blocks for k in range(h1-h0) if human[h0+k]==bovine[b0+k])
aligned=sum(h1-h0 for (h0,h1),(b0,b1) in blocks)
bov_to_hum={b0+k+1:h0+k+1 for (h0,h1),(b0,b1) in blocks for k in range(h1-h0)}
sequence={'human_length':len(human),'bovine_length':len(bovine),'aligned_columns':aligned,
          'identical_columns':identical,'identity':identical/aligned}

# --- Direct contacts and pocket geometry ---
structures={};atomic={}
for pdb in PD:
    df=load_atoms(pdb);atomic[pdb]=df
    components=sorted(set(df[df['group_PDB']=='HETATM']['label_comp_id']))
    entry=json.loads((DATA/f'entry_{pdb}.json').read_text())
    info={'resolution':entry['rcsb_entry_info'].get('resolution_combined'),
          'method':entry.get('exptl',[{}])[0].get('method'),'nonpolymer_components':components,
          'ligands':{}}
    aligns=entity_alignment(pdb)
    for comp in ['XB2','2OW','ADP','PO4']:
        instances=ligand_instances(df,comp)
        if not instances:continue
        contacts=[];pockets=[]
        for lig in instances:
            residues,pairs=protein_contacts(df,lig)
            mapped={}
            for (chain,seq,res,ent),distance in residues.items():
                pos,acc=uniprot_position(pdb,ent,seq,aligns)
                if pos and acc in ('P12883','Q9BE39'):
                    key=bov_to_hum.get(pos,pos) if acc=='Q9BE39' else pos
                    mapped[(chain,key,seq1(res))]=round(distance,3)
            contacts.append({'chain':lig.iloc[0]['label_asym_id'],'auth_seq':lig.iloc[0]['auth_seq_id'],
                             'contact_residues':len(residues),'contact_atom_pairs':pairs,
                             'MYH7_pocket':[f'{aa}{pos}' for (_,pos,aa),_ in sorted(mapped.items(),key=lambda z:z[0][1])],
                             'min_distances':[v for _,v in sorted(mapped.items(),key=lambda z:z[0][1])]})
            pockets.append(set(pos for (_,pos,aa) in mapped))
        info['ligands'][comp]={'instances':len(instances),'contacts':contacts,
                               'union_human_positions':sorted(set().union(*pockets)) if pockets else []}
    if 'XB2' in info['ligands']:
        info['XB2_to_ADP_min_A']=min_ligand_distance(df,'XB2','ADP')
        info['XB2_to_PO4_min_A']=min_ligand_distance(df,'XB2','PO4')
    if '2OW' in info['ligands']:
        info['2OW_to_ADP_min_A']=min_ligand_distance(df,'2OW','ADP')
    info['interhead']=interhead_contacts(df,pdb)
    structures[pdb]=info

# Pocket overlaps, always in human-P12883 residue coordinates.
def pocket(pdb,comp):return set(structures[pdb]['ligands'][comp]['union_human_positions'])
def jaccard(a,b):return len(a&b)/len(a|b) if a|b else None
pocket_xb2={p:pocket(p,'XB2') for p in PD if 'XB2' in structures[p]['ligands']}
overlaps={'consensus_XB2_positions':sorted(set.intersection(*pocket_xb2.values())),
          'union_XB2_positions':sorted(set.union(*pocket_xb2.values())),
          'pairwise':{}}
for p,a in pocket_xb2.items():
    for q,b in pocket_xb2.items():
        if p<q:overlaps['pairwise'][f'{p}:{q}']={'jaccard':jaccard(a,b),'intersection':len(a&b),'union':len(a|b)}
overlaps['8QYR_XB2_vs_8QYU_2OW']={'jaccard':jaccard(pocket('8QYR','XB2'),pocket('8QYU','2OW')),
  'intersection':sorted(pocket('8QYR','XB2')&pocket('8QYU','2OW'))}
for p in pocket_xb2:
    if 'ADP' in structures[p]['ligands']:
        overlaps[f'{p}_XB2_vs_ADP']={'jaccard':jaccard(pocket(p,'XB2'),pocket(p,'ADP')),
          'intersection':sorted(pocket(p,'XB2')&pocket(p,'ADP'))}

# Sequence identity at the bovine X-ray drug pocket after bovine->human mapping.
bovine_pocket=pocket('8QYR','XB2')
sequence['bovine_XB2_pocket_positions']=len(bovine_pocket)
sequence['bovine_XB2_pocket_identical_in_human']=sum(
    human[pos-1]==bovine[bpos-1] for pos,bpos in [(p,next((b for b,h in bov_to_hum.items() if h==p),None)) for p in bovine_pocket] if bpos)
# That mapping is 1-to-1 for aligned positions; verify via the alignment blocks directly.
seq_pairs={b0+k+1:(human[h0+k],bovine[b0+k]) for (h0,h1),(b0,b1) in blocks for k in range(h1-h0)}
pocket_bovine_positions=[]
for (_,seq,_,ent),_ in []:pass
# derive from un-mapped 8QYR contacts, which are bovine positions
raw8=ligand_instances(atomic['8QYR'],'XB2')[0];res8,_=protein_contacts(atomic['8QYR'],raw8)
raw_positions={int(seq) for (_,seq,_,ent),_ in res8.items() if uniprot_position('8QYR',ent,int(seq),entity_alignment('8QYR'))[1]=='Q9BE39'}
sequence['raw_bovine_XB2_contact_positions']=len(raw_positions)
sequence['raw_bovine_XB2_contacts_identical']=sum(seq_pairs[p][0]==seq_pairs[p][1] for p in raw_positions if p in seq_pairs)

# --- Matched structural controls ---
pairs=[('9YP9','9YOP','mavacamten_docked_vs_ligand_free_docked'),
       ('9YR7','9YRG','mavacamten_undocked_vs_ligand_free_undocked'),
       ('9YP9','9YP4','mavacamten_docked_vs_omecamtiv_docked'),
       ('9YR7','9YRH','mavacamten_undocked_vs_omecamtiv_undocked')]
comparisons={label:compare_structures(a,b) for a,b,label in pairs}
for label,value in comparisons.items():
    a=[x for x in pairs if x[2]==label][0]
    if value:value.update({'interhead_A':structures[a[0]]['interhead'],'interhead_B':structures[a[1]]['interhead']})

# Raw cryo-EM image counts, used only as deposited numerical metadata.
emdb={}
for path in DATA.glob('EMD-*.json'):
    x=json.loads(path.read_text());sd=x.get('structure_determination_list',{}).get('structure_determination',[{}])[0]
    ip=sd.get('image_processing',[{}])[0];fr=ip.get('final_reconstruction',{});ps=ip.get('particle_selection',[{}])[0]
    emdb[path.stem]={'number_images_used':fr.get('number_images_used'),'number_classes':ip.get('final_three_d_classification',{}).get('number_classes'),
                     'number_selected':ps.get('number_selected'),'resolution_A':fr.get('resolution',{}).get('valueOf_')}

results={'chemical_identity':chemical,'ortholog_sequence':sequence,'structures':structures,
         'pocket_overlaps':overlaps,'matched_structure_comparisons':comparisons,'EMDB_particle_counts':emdb}
write_json('structure_chemistry_results.json',results)
print(json.dumps({'chemical_identity':chemical,'ortholog_sequence':sequence,'pocket_overlaps':{k:v for k,v in overlaps.items() if 'pairwise' not in k},
 'matched_structure_comparisons':comparisons,'EMDB_particle_counts':emdb},indent=2,default=lambda value: value.item() if isinstance(value,np.generic) else str(value))[:30000])

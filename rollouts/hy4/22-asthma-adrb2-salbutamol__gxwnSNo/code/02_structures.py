import numpy as np, json
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Align import PairwiseAligner
from Bio.Data.IUPACData import protein_letters_3to1
from Bio.Align import substitution_matrices

def atom_table(e):
    d=MMCIF2Dict(f'structures/pdb/{e}.cif')
    keys=['_atom_site.group_PDB','_atom_site.id','_atom_site.type_symbol','_atom_site.label_atom_id',
          '_atom_site.label_comp_id','_atom_site.label_asym_id','_atom_site.label_entity_id',
          '_atom_site.label_seq_id','_atom_site.auth_asym_id','_atom_site.auth_seq_id','_atom_site.pdbx_PDB_ins_code',
          '_atom_site.Cartn_x','_atom_site.Cartn_y','_atom_site.Cartn_z','_atom_site.pdbx_PDB_model_num']
    cols=[d[k] for k in keys]
    recs=[dict(zip(keys,c)) for c in zip(*cols)]
    for r in recs:
        r['xyz']=np.array([float(r['_atom_site.Cartn_x']),float(r['_atom_site.Cartn_y']),float(r['_atom_site.Cartn_z'])])
    ents=dict(zip(d['_entity.id'],d['_entity.pdbx_description']))
    return recs,ents,d

def heavy(r): return r['_atom_site.type_symbol'] not in ('H','D')

def contacts(lig, prot, cutoff=4.0):
    out={}
    for l in lig:
        if not heavy(l): continue
        for p in prot:
            if not heavy(p): continue
            dd=np.linalg.norm(l['xyz']-p['xyz'])
            if dd<cutoff:
                key=(p['_atom_site.auth_asym_id'],p['_atom_site.auth_seq_id'],p['_atom_site.label_comp_id'])
                out[key]=min(out.get(key,99),dd)
    return out

def ca_sequence(recs, chain):
    seen={}; seq=[]; nums=[]
    for r in recs:
        if r['_atom_site.auth_asym_id']!=chain or r['_atom_site.label_atom_id']!='CA': continue
        n=r['_atom_site.auth_seq_id']
        if n in seen: continue
        seen[n]=1
        comp=r['_atom_site.label_comp_id'].capitalize()
        seq.append(protein_letters_3to1.get(comp,'X')); nums.append(n)
    return ''.join(seq),nums

specs={'7DHI':('68H','R','Beta-2 adrenergic receptor'),
       '7DHR':('5FW','R','Beta-2 adrenergic receptor'),
       '2RH1':('CAU','A','beta-2-adrenergic receptor/T4-lysozyme chimera'),
       '2Y04':('68H',None,'BETA-1 ADRENERGIC RECEPTOR'),
       '6H7M':('68H',None,'Beta-1 adrenergic receptor')}
result={}
for e,(ligid,chain,entname) in specs.items():
    recs,ents,d=atom_table(e)
    lig=[r for r in recs if r['_atom_site.label_comp_id']==ligid and r['_atom_site.pdbx_PDB_model_num']=='1']
    chains=sorted(set(r['_atom_site.auth_asym_id'] for r in lig))
    print('\n===',e,ents.get('1'),'| ligand',ligid,'chains',chains,'atoms',len(lig))
    ent_desc={v:k for k,v in ents.items()}
    eid=ent_desc[entname]
    rec_chains=sorted(set(r['_atom_site.auth_asym_id'] for r in recs if r['_atom_site.label_entity_id']==eid))
    print(' receptor entity',eid,'chains',rec_chains)
    allc={}
    for lc in chains:
        lg=[r for r in lig if r['_atom_site.auth_asym_id']==lc]
        pr=[r for r in recs if r['_atom_site.auth_asym_id'] in rec_chains and r['_atom_site.group_PDB']=='ATOM' and r['_atom_site.pdbx_PDB_model_num']=='1']
        cc=contacts(lg,pr)
        print('  ligand copy chain',lc,'n heavy',sum(heavy(x) for x in lg),'n contacts',len(cc))
        print('  residues:',[(k[1],k[2],round(v,2)) for k,v in sorted(cc.items(),key=lambda x:int(x[0][1]))])
        allc[lc]=cc
    result[e]={'ligand':ligid,'ligand_chains':chains,'receptor_chains':rec_chains,
               'contacts':{c:[[k[1],k[2],round(v,2)] for k,v in cc.items()] for c,cc in allc.items()},
               'entities':ents}
    # activation geometry (beta2 numbering): TM3 3.50 (R131) and TM6 6.34 (L272)
    if entname.startswith('Beta-2') or 'beta-2' in entname:
        for rc in rec_chains:
            cas={r['_atom_site.auth_seq_id']:r['xyz'] for r in recs if r['_atom_site.auth_asym_id']==rc and r['_atom_site.label_atom_id']=='CA'}
            for pair in [('131','272'),('131','270'),('113','293')]:
                if pair[0] in cas and pair[1] in cas:
                    print('  CA distance',rc,pair,round(float(np.linalg.norm(cas[pair[0]]-cas[pair[1]])),2))
                    result[e].setdefault('ca_dist',{})[f'{rc}:{pair[0]}-{pair[1]}']=round(float(np.linalg.norm(cas[pair[0]]-cas[pair[1]])),2)
    # receptor-Gs interface for cryo-EM complexes
    if e.startswith('7'):
        gs='Guanine nucleotide-binding protein G(s) subunit alpha isoforms short'
        gid=ent_desc.get(gs)
        if gid:
            gchains=sorted(set(r['_atom_site.auth_asym_id'] for r in recs if r['_atom_site.label_entity_id']==gid))
            pr=[r for r in recs if r['_atom_site.auth_asym_id'] in rec_chains and heavy(r) and r['_atom_site.group_PDB']=='ATOM']
            ga=[r for r in recs if r['_atom_site.auth_asym_id'] in gchains and heavy(r) and r['_atom_site.group_PDB']=='ATOM']
            A=np.array([r['xyz'] for r in pr]); B=np.array([r['xyz'] for r in ga])
            from scipy.spatial.distance import cdist
            D=cdist(A,B)
            npairs=int((D<4.5).sum())
            pres=sorted(set((pr[i]['_atom_site.auth_seq_id'],pr[i]['_atom_site.label_comp_id']) for i,j in np.argwhere(D<4.5)))
            print('  Gs alpha chain',gchains,'receptor-Gs heavy atom pairs <4.5A',npairs,'receptor residues',len(pres))
            result[e]['gs_interface']={'pairs':npairs,'receptor_residues':len(pres),'residues':pres[:30]}

# beta1 vs beta2 pocket residue comparison via CA-sequence alignment
recs7,ents7,_=atom_table('7DHI')
seq7,nums7=ca_sequence(recs7,'R')
for e,chain in [('2Y04','A'),('6H7M','A')]:
    recs,ents,_=atom_table(e)
    seq,nums=ca_sequence(recs,chain)
    al=PairwiseAligner(); al.mode='global'; al.open_gap_score=-10; al.extend_gap_score=-0.5
    al.substitution_matrix=substitution_matrices.load('BLOSUM62')
    a=al.align(seq7,seq)[0]
    map7to1={}
    for (s7,e7),(s1,e1) in zip(a.aligned[0],a.aligned[1]):
        for k in range(e7-s7):
            if s1+k<len(seq): map7to1[nums7[s7+k]]=(nums[s1+k],seq[s1+k],seq7[s7+k])
    cc=result['7DHI']['contacts']['R']
    print('\n=== pocket comparison beta2 (7DHI) vs beta1',e,'chain',chain)
    ncons=ndiff=0
    for num,comp,dist in cc:
        m=map7to1.get(str(num))
        if m:
            same=m[1]==protein_letters_3to1.get(comp.capitalize(),'X')
            ncons+=same; ndiff+=not same
            print('  beta2',comp,num,'-> beta1',m[1],m[0],'conserved' if same else 'DIVERGENT','min dist',dist)
    print('  conserved',ncons,'divergent',ndiff,'of',len(cc))
    result[e]['pocket_map']={'conserved':ncons,'divergent':ndiff,'total':len(cc)}
json.dump(result,open('tables/structure_results.json','w'),indent=1,default=str)

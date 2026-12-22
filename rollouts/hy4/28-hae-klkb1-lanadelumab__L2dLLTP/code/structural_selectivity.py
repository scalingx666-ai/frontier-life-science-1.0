"""Structure-based epitope comparison with related human serine proteases.

Each homolog protease domain is superposed on the KLKB1 antigen chain of 4OGY by
sequence-aligned Calpha Kabsch fits. Epitope-position residue identity, backbone
deviation, and steric clash of the homolog with the bound Fab are measured.
Writes tables/structural_selectivity.tsv, tables/structural_epitope_positions.tsv
"""
import numpy as np,pandas as pd,gemmi
from Bio import Align
from scipy.spatial import cKDTree
from structure_utils import atoms,subset,rmsd

D='/app/analysis/data'; T='/app/analysis/tables'
gl=Align.PairwiseAligner(); gl.mode='local'; gl.substitution_matrix=Align.substitution_matrices.load('BLOSUM62')
gl.open_gap_score=-11; gl.extend_gap_score=-1

def load(pdb):
    st=gemmi.read_structure(f'{D}/{pdb}.cif'); st.setup_entities(); st.remove_hydrogens(); st.remove_waters(); return st
def residues(st,chain):
    d=atoms(st,chains=[chain]); out=[]; last=None
    for i in range(len(d['xyz'])):
        n=int(d['resnum'][i])
        if n!=last:
            ca=np.where((d['resnum']==n)&(d['atom']=='CA'))[0]
            out.append(dict(num=n,aa=d['aa'][i],ca=d['xyz'][ca[0]] if len(ca) else np.array([np.nan]*3))); last=n
    return out,d

ref=load('4OGY'); refd=atoms(ref,chains=['A','H','L'])
FAB=subset(refd,refd['chain']!='A'); AG=subset(refd,refd['chain']=='A')
R,ad=residues(ref,'A')
rseq=''.join(x['aa'] for x in R)
ep=[int(x[1:]) for x in sorted(set.intersection(*[set(s.split(',')) for s in pd.read_csv(T+'/interface_summary.tsv',sep='\t').epitope]),key=lambda x:int(x[1:]))]
epseq={x['num']:x['aa'] for x in R}
treeFab=cKDTree(FAB['xyz'])

HOMO=[('F11','1ZJD','A'),('F12','6B74','B'),('PLG','1BML','A'),('F2','1PPB','H'),
      ('F10','1FAX','A'),('PRSS1','2RA3','A'),('KLK1','1SPJ','A'),('C1S','1ELV','A'),
      ('KLKB1_control','5TJX','A')]
rows=[];det=[]
for gene,pdb,ch in HOMO:
    st=load(pdb); H,hd=residues(st,ch); hseq=''.join(x['aa'] for x in H)
    al=gl.align(rseq,hseq)[0]
    pairs=[]
    for (i0,i1),(j0,j1) in zip(*al.aligned):
        for k in range(i1-i0): pairs.append((i0+k,j0+k))
    P=np.array([R[i]['ca'] for i,j in pairs]); Q=np.array([H[j]['ca'] for i,j in pairs])
    ok=np.isfinite(P).all(1)&np.isfinite(Q).all(1); P=P[ok]; Q=Q[ok]; pairs=[p for p,o in zip(pairs,ok) if o]
    r,rot,t=rmsd(Q,P)
    identity=np.mean([R[i]['aa']==H[j]['aa'] for i,j in pairs])
    ep_pairs=[(i,j) for i,j in pairs if R[i]['num'] in ep]
    ep_id=np.mean([R[i]['aa']==H[j]['aa'] for i,j in ep_pairs]) if ep_pairs else np.nan
    ep_dev=np.mean([np.linalg.norm(H[j]['ca']@rot+t-R[i]['ca']) for i,j in ep_pairs]) if ep_pairs else np.nan
    core_dev=np.mean([np.linalg.norm(H[j]['ca']@rot+t-R[i]['ca']) for i,j in pairs])
    # clash of the homolog (protease chain only) with the Fab, after superposition
    xyz=hd['xyz']@rot+t; dd,_=treeFab.query(xyz)
    rows.append(dict(gene=gene,pdb=pdb,chain=ch,n_residues=len(H),n_aligned_CA=len(pairs),
        alignment_rmsd=r,overall_identity=identity,n_epitope_aligned=len(ep_pairs),
        epitope_identity=ep_id,mean_epitope_CA_deviation=ep_dev,mean_core_CA_deviation=core_dev,
        homolog_atoms_clashing_with_Fab_lt2A=int((dd<2).sum()),min_dist_to_Fab=dd.min()))
    for i,j in ep_pairs:
        det.append(dict(gene=gene,pdb=pdb,KLKB1_position=R[i]['num'],KLKB1_aa=R[i]['aa'],
                        homolog_resnum=H[j]['num'],homolog_aa=H[j]['aa'],
                        identical=R[i]['aa']==H[j]['aa'],
                        CA_deviation=np.linalg.norm(H[j]['ca']@rot+t-R[i]['ca'])))
s=pd.DataFrame(rows); s.to_csv(T+'/structural_selectivity.tsv',sep='\t',index=False)
pd.DataFrame(det).to_csv(T+'/structural_epitope_positions.tsv',sep='\t',index=False)
print(s.to_string(index=False,float_format=lambda x:f'{x:.3f}'))

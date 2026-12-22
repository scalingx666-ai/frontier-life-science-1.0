"""Map the measured Fab epitope onto the substrate-binding subsites of kallikrein."""
import numpy as np,pandas as pd,gemmi
from Bio import Align
from scipy.spatial import cKDTree
from structure_utils import atoms,subset,rmsd,contacts
D='/app/analysis/data'; T='/app/analysis/tables'
gl=Align.PairwiseAligner(); gl.mode='global'; gl.substitution_matrix=Align.substitution_matrices.load('BLOSUM62')
gl.open_gap_score=-11; gl.extend_gap_score=-1
def load(p):
    s=gemmi.read_structure(f'{D}/{p}.cif'); s.setup_entities(); s.remove_hydrogens(); s.remove_waters(); return s
def res(st,c):
    d=atoms(st,chains=[c]); out=[]; last=None
    for i in range(len(d['xyz'])):
        n=int(d['resnum'][i])
        if n!=last:
            ca=np.where((d['resnum']==n)&(d['atom']=='CA'))[0]
            out.append(dict(num=n,aa=d['aa'][i],ca=d['xyz'][ca[0]] if len(ca) else np.array([np.nan]*3))); last=n
    return out,d
def sup(ref,mov):
    a=''.join(x['aa'] for x in ref); b=''.join(x['aa'] for x in mov); al=gl.align(a,b)[0]
    P=[];Q=[]
    for (i0,i1),(j0,j1) in zip(*al.aligned):
        for k in range(i1-i0):
            p=ref[i0+k]['ca']; q=mov[j0+k]['ca']
            if np.isfinite(p).all() and np.isfinite(q).all(): P.append(p);Q.append(q)
    return rmsd(np.array(Q),np.array(P))
ref=load('4OGY'); rd=atoms(ref,chains=['A','H','L']); AG=subset(rd,rd['chain']=='A'); FAB=subset(rd,rd['chain']!='A')
R,_=res(ref,'A')
# substrate-like peptide 9VWT chain B
st=load('9VWT'); M,md=res(st,'A'); rms,rot,t=sup(R,M)
dp=atoms(st,chains=['B']); pep=dp['xyz']@rot+t
# kallikrein residues within 4 A of peptide -> substrate-binding groove
ia,ib,dist=contacts(AG,{'xyz':pep,'radius':np.full(len(pep),1.7)},4.0)
groove=sorted(set(AG['resnum'][ia]))
print('9VWT peptide-contacting KLKB1 residues (4 A):',groove)
# measured epitope
sm=pd.read_csv(T+'/interface_summary.tsv',sep='\t')
ep_union=sorted(set.union(*[set(x.split(',')) for x in sm.epitope]),key=lambda x:int(x[1:]))
ep_core=sorted(set.intersection(*[set(x.split(',')) for x in sm.epitope]),key=lambda x:int(x[1:]))
epnum=[int(x[1:]) for x in ep_union]; core_num=[int(x[1:]) for x in ep_core]
print('epitope union',len(epnum),'core',len(core_num),'groove',len(groove),'overlap',sorted(set(groove)&set(epnum)))
# CDR3 arginine vs S1 benzamidine (2ANY)
st2=load('2ANY'); M2,_=res(st2,'A'); rms2,rot2,t2=sup(R,M2)
lig=atoms(st2,polymer=False,ligands={'BEN'}); ben=lig['xyz']@rot2+t2
argz=FAB['xyz'][(FAB['chain']=='H')&(FAB['resnum']==106)&np.isin(FAB['atom'],['CZ','NH1','NH2'])]
benam=ben[np.isin(lig['atom'],['C','N1','N2'])]
from scipy.spatial.distance import cdist
print('min distance H:Arg106 guanidinium to benzamidine amidine:',round(cdist(argz,benam).min(),2))
print('min distance H:Arg106 guanidinium to S1 Asp572 carboxylate:',round(cdist(argz,AG['xyz'][(AG['resnum']==572)&np.isin(AG['atom'],['OD1','OD2'])]).min(),2))
pd.DataFrame([dict(metric='epitope_union',n=len(epnum)),dict(metric='groove_9VWT_peptide_4A',n=len(groove)),
              dict(metric='overlap_epitope_groove',n=len(set(groove)&set(epnum))),
              dict(metric='overlap_core_epitope_groove',n=len(set(groove)&set(core_num)))]
             ).to_csv(T+'/subsite_overlap.tsv',sep='\t',index=False)
# loop/gap analysis for homologs
sd=pd.read_csv(T+'/structural_epitope_positions.tsv',sep='\t')
ss=pd.read_csv(T+'/structural_selectivity.tsv',sep='\t')
q=sd.groupby('gene').agg(n_ep=('KLKB1_position','size'),ep_id=('identical','mean'),
                          mean_dev=('CA_deviation','mean'),n_dev_gt2=('CA_deviation',lambda x:(x>2).sum()),
                          n_mismatch=('identical',lambda x:(~x).sum()))
print(q.join(ss.set_index('gene')[['alignment_rmsd','overall_identity']]).to_string(float_format=lambda x:f'{x:.3f}'))
q.to_csv(T+'/epitope_structural_summary.tsv',sep='\t')

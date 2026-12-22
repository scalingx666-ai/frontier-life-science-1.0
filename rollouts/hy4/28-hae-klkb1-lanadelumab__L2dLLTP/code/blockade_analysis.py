"""Steric-blockade analysis from superposed kallikrein co-structures.

4OGY (Fab+KLKB1) is the reference. Kallikrein structures with active-site ligands
(9VWT peptide, 2ANY benzamidine, 5TJX GBT, 6O1S 7SD) are superposed on the antigen
chain; ligand/Fab overlap is measured. 4PUB free Fab gives a conformational control.
Writes tables/blockade.tsv, tables/fab_superposition.tsv, tables/active_site_sasa.tsv
"""
import os, json
import numpy as np, pandas as pd, gemmi
from Bio import Align
from scipy.spatial import cKDTree
from structure_utils import atoms,subset,sasa,contacts,rmsd,ca_by_resnum

D='/app/analysis/data'; T='/app/analysis/tables'
aligner=Align.PairwiseAligner(); aligner.mode='global'
aligner.substitution_matrix=Align.substitution_matrices.load('BLOSUM62')
aligner.open_gap_score=-11; aligner.extend_gap_score=-1

def load(pdb):
    st=gemmi.read_structure(f'{D}/{pdb}.cif'); st.setup_entities(); st.remove_hydrogens(); st.remove_waters()
    return st

def chain_residues(st,c):
    """ordered (resnum, one-letter, CA coord, atom-array-index) for a polymer chain."""
    d=atoms(st,chains=[c]); out=[]; last=None; idx=0
    for i in range(len(d['xyz'])):
        n=int(d['resnum'][i])
        if n!=last:
            ca=np.where((d['resnum']==n)&(d['atom']=='CA'))[0]
            out.append((n,d['aa'][i],d['xyz'][ca[0]] if len(ca) else np.array([np.nan]*3))); last=n
    return out,d

def superimpose(ref_res, mov_res):
    """Align sequences of residue lists, return rotation/translation (mov->ref) and mapped pairs."""
    a=''.join(x[1] for x in ref_res); b=''.join(x[1] for x in mov_res)
    al=aligner.align(a,b)[0]
    P=[];Q=[]
    for (i0,i1),(j0,j1) in zip(*al.aligned):
        for k in range(i1-i0):
            p=ref_res[i0+k][2]; q=mov_res[j0+k][2]
            if np.isfinite(p).all() and np.isfinite(q).all(): P.append(p);Q.append(q)
    rms,R,t=rmsd(np.array(Q),np.array(P))
    return rms,R,t,len(P)

def apply(coords,R,t): return coords@R+t

# reference complex
ref=load('4OGY'); refd=atoms(ref,chains=['A','H','L'])
AG=subset(refd,refd['chain']=='A'); FAB=subset(refd,refd['chain']!='A')
ref_res,_=chain_residues(ref,'A')
serOG=AG['xyz'][(AG['resnum']==578)&(AG['atom']=='OG')][0]
aspS1=AG['xyz'][(AG['resnum']==572)&(AG['atom']=='OD1')][0]

# ---- superposition of liganded kallikrein structures ----
LIG=[('9VWT','A','B','peptide inhibitor (9VWT chain B)'),
     ('2ANY','A',None,'benzamidine S1 marker (BEN)'),
     ('5TJX','A',None,'active-site inhibitor GBT'),
     ('6O1S','E',None,'active-site inhibitor 7SD')]
rows=[]
for pdb,agchain,pepchain,desc in LIG:
    st=load(pdb); mov_res,_=chain_residues(st,agchain)
    rms,R,t,n=superimpose(ref_res,mov_res)
    # gather ligand atoms
    dl=atoms(st,polymer=False,ligands={'BEN','GBT','7SD'} if pepchain is None else None)
    if pepchain is not None:
        dp=atoms(st,chains=[pepchain]); coords=apply(dp['xyz'],R,t)
        lig_name='peptide'; nlig=len(coords)
        resids=dp['resnum']
    else:
        coords=apply(dl['xyz'],R,t); lig_name=','.join(sorted(set(dl['resname']))); nlig=len(coords); resids=dl['resnum']
    tree=cKDTree(FAB['xyz']); dd,_=tree.query(coords)
    # peptide/ligand SASA alone and in presence of Fab
    if pepchain is not None:
        sa_lig=sasa(dp); sa_complex=sasa(dict(xyz=np.vstack([coords,FAB['xyz']]),
                                           radius=np.concatenate([dp['radius'],FAB['radius']])))
        occl=1-sa_complex[:nlig].sum()/sa_lig.sum()
    else:
        # ligand atoms: use carbon radii
        rad=np.full(nlig,1.7)
        sa_lig=sasa(dict(xyz=coords,radius=rad),480)
        sa_complex=sasa(dict(xyz=np.vstack([coords,FAB['xyz']]),radius=np.concatenate([rad,FAB['radius']])),480)
        occl=1-sa_complex[:nlig].sum()/sa_lig.sum()
    rows.append(dict(structure=pdb,description=desc,alignment_rms=round(rms,2),n_aligned_CA=n,
        ligand=lig_name,n_ligand_atoms=nlig,min_dist_to_Fab=round(dd.min(),2),
        n_atoms_lt2A=int((dd<2).sum()),n_atoms_lt3A=int((dd<3).sum()),
        n_atoms_lt4A=int((dd<4).sum()),mean_dist=round(dd.mean(),2),
        ligand_SASA=round(sa_lig.sum(),1),fraction_SASA_occluded_by_Fab=round(occl,3),
        min_dist_to_Ser578OG=round(np.linalg.norm(coords-serOG,axis=1).min(),2),
        min_dist_to_Asp572OD1=round(np.linalg.norm(coords-aspS1,axis=1).min(),2)))
bdf=pd.DataFrame(rows); bdf.to_csv(T+'/blockade.tsv',sep='\t',index=False)
print(bdf.to_string(index=False))

# ---- active-site cleft accessibility ----
cleft=np.linalg.norm(AG['xyz']-serOG,axis=1)<12
saAg=sasa(AG,480)
saCx=sasa(dict(xyz=np.vstack([AG['xyz'],FAB['xyz']]),radius=np.concatenate([AG['radius'],FAB['radius']])),480)
cleftAg=saAg[cleft].sum(); cleftCx=saCx[:len(AG['xyz'])][cleft].sum()
allAg=saAg.sum(); allCx=saCx[:len(AG['xyz'])].sum()
print('cleft SASA alone',round(cleftAg,1),'with Fab',round(cleftCx,1),'occluded',round(1-cleftCx/cleftAg,3))
print('whole antigen SASA alone',round(allAg,1),'with Fab',round(allCx,1),'occluded',round(1-allCx/allAg,3))
pd.DataFrame([dict(region='within12A_of_Ser578OG',SASA_alone=cleftAg,SASA_with_Fab=cleftCx,fraction_occluded=1-cleftCx/cleftAg),
              dict(region='whole_protease_domain',SASA_alone=allAg,SASA_with_Fab=allCx,fraction_occluded=1-allCx/allAg)]).to_csv(T+'/active_site_sasa.tsv',sep='\t',index=False)

# ---- specificity control: random rotations of the 9VWT peptide about catalytic Ser ----
st=load('9VWT'); mov_res,_=chain_residues(st,'A'); rms,R,t,n=superimpose(ref_res,mov_res)
dp=atoms(st,chains=['B']); coords=apply(dp['xyz'],R,t)
tree=cKDTree(FAB['xyz'])
def clash(c): return int((tree.query(c)[0]<2).sum())
obs=clash(coords)
rng=np.random.default_rng(0); null=[]
center=coords.mean(0)
for _ in range(1000):
    # random rigid rotation about peptide centroid, plus small random translation around active site
    M=rng.normal(size=(3,3)); Q,_=np.linalg.qr(M)
    if np.linalg.det(Q)<0: Q[:,0]*=-1
    c=(coords-center)@Q+center+rng.normal(0,1.0,3)
    null.append(clash(c))
null=np.array(null)
print('peptide clash control: observed',obs,'random rotations mean',round(null.mean(),2),
      'p(>=obs)',round((null>=obs).mean(),4),'95th pct',np.percentile(null,95))

# ---- Fab conformation control: free Fab (4PUB) aligned onto bound Fab (4OGY) ----
free=load('4PUB'); fr=[]; bd=[]
for fc,bc in [('H','H'),('L','L')]:
    Fres,freecoords=chain_residues(free,fc); Bres,_=chain_residues(ref,bc)
    fmap={n:p for n,a,p in Fres}; bmap={n:p for n,a,p in Bres}
    common=sorted(set(fmap)&set(bmap))
    P=np.array([bmap[n] for n in common]); Q=np.array([fmap[n] for n in common])
    rmsd_all,R2,t2=rmsd(Q,P)
    fw=[n for n in common if not any(a<=n<=b for a,b,_ in [ (26,35,''),(50,66,''),(98,111,'') ] if bc=='H')]
    # CDR intervals by chain
    cdrs=[(24,34),(50,56),(89,96)] if bc=='L' else [(26,35),(50,66),(98,111)]
    inc=lambda n:any(a<=n<=b for a,b in cdrs)
    cdr_common=[n for n in common if inc(n)]; fr_common=[n for n in common if not inc(n)]
    rmsd_cdr,_,_=rmsd(np.array([fmap[n] for n in cdr_common]),np.array([bmap[n] for n in cdr_common]))
    rmsd_fr,_,_=rmsd(np.array([fmap[n] for n in fr_common]),np.array([bmap[n] for n in fr_common]))
    # after framework-only superposition, CDR displacement
    Qfr=np.array([fmap[n] for n in fr_common]); Pfr=np.array([bmap[n] for n in fr_common])
    rms_fr,Rfr,tfr=rmsd(Qfr,Pfr)
    Qcdr=np.array([fmap[n] for n in cdr_common]); Pcdr=np.array([bmap[n] for n in cdr_common])
    dev=np.linalg.norm(apply(Qcdr,Rfr,tfr)-Pcdr,axis=1)
    fr.append(dict(chain=bc,n_common=len(common),rmsd_all_common=rmsd_all,rmsd_cdr=rmsd_cdr,
                   rmsd_framework=rmsd_fr,n_cdr=len(cdr_common),
                   mean_CDR_dev_after_framework_fit=dev.mean(),max_CDR_dev_after_framework_fit=dev.max()))
fdf=pd.DataFrame(fr); fdf.to_csv(T+'/fab_superposition.tsv',sep='\t',index=False)
print(fdf.to_string(index=False))

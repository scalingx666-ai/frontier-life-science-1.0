"""Independent convergence: do other TNIK co-crystal ligands occupy the same ATP pocket as rentosertib?"""
import numpy as np, pandas as pd, os
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial import cKDTree
D='/app/data'; T='/app/analysis/tables'
ADD={'HOH','EDO','MG','SO4','GOL','DMS','ACT','NA','CL','FMT','PEG','MES','TRS','EPE','PO4','CIT','IPA','1PE','PGE','PG4','BME','DTT','IMD','N','CO3','UNX','ATP','ADP','ANP','AMP','ZN','CA','K','BR','IOD','NO3','ACY','ETF','P6G','2PE','CRY','TLA'}
def atoms(pdb):
    d=MMCIF2Dict(f'{D}/{pdb}.cif')
    A=pd.DataFrame({k.replace('_atom_site.',''):v for k,v in d.items() if k.startswith('_atom_site.')})
    for c in ['Cartn_x','Cartn_y','Cartn_z','auth_seq_id','occupancy']: A[c]=pd.to_numeric(A[c],errors='coerce')
    A=A[A.pdbx_PDB_model_num.astype(str)=='1']
    A['coord']=list(A[['Cartn_x','Cartn_y','Cartn_z']].values.astype(float))
    return A,d
A0,d0=atoms('8ZML')
def ca(A,ch=None):
    x=A[(A.group_PDB=='ATOM')&(A.label_atom_id=='CA')&(A.label_alt_id.isin(['.','?','A']))]
    if ch is not None: x=x[x.auth_asym_id==ch]
    return x.drop_duplicates(['auth_asym_id','auth_seq_id']).set_index('auth_seq_id')['coord']
ref=ca(A0,'A')
rent=A0[(A0.label_comp_id=='A1D8H')&(A0.auth_asym_id=='A')]; rc=np.mean(np.vstack(rent.coord.values),axis=0)
def kabsch(P,Q):
    Pc=P-P.mean(0); Qc=Q-Q.mean(0)
    U,S,Vt=np.linalg.svd(Pc.T@Qc)
    dsign=np.sign(np.linalg.det(U@Vt)); Dm=np.diag([1,1,dsign])
    R=U@Dm@Vt
    return R,Q.mean(0)-P.mean(0)@R
print('Reference 8ZML chain A: CA residues',len(ref),'rentosertib centroid',np.round(rc,2))
print(f'{"PDB":6s} {"ligands":42s} {"CA_used":>7s} {"RMSD_A":>8s} {"centroid_dist_A":>15s} {"contact_overlap":>15s}')
rows=[]
for pdb in ['5AX9','5CWZ','5D7A','6RA5','6RA7','8X88','7XZQ','7XZR','8WM0','9XW0','7L1X']:
    try: A,d=atoms(pdb)
    except Exception as e: print(pdb,'ERR',e); continue
    cands=[c for c in A.label_comp_id.unique() if c not in ADD and len(c)<=5 and c not in ('HOH',)]
    het=A[(A.group_PDB=='HETATM')]
    for ch in het.auth_asym_id.unique()[:2]:
        c=ca(A,ch)
        common=[i for i in ref.index if i in c.index]
        if len(common)<100: continue
        P=np.vstack(ref.loc[common].values); Q=np.vstack(c.loc[common].values)
        R,t=kabsch(Q,P); rms=np.sqrt(((Q@R+t-P)**2).sum(1).mean())
        tr=lambda v: v@R+t
        # rentosertib contacts in reference (4 A)
        p0=A0[(A0.group_PDB=='ATOM')&(A0.auth_asym_id=='A')]
        tree=cKDTree(np.vstack(p0.coord.values))
        hit=set(p0.iloc[j].auth_seq_id for inds in cKDTree(np.vstack(p0.coord.values)).query_ball_point(np.vstack(rent.coord.values),4.0) for j in inds)
        hit={int(float(x)) for x in hit}
        for lig in cands:
            L=het[(het.label_comp_id==lig)&(het.auth_asym_id==ch)]
            if len(L)<8 or L.type_symbol.eq('H').all(): continue
            xyz=np.vstack(L.coord.values)
            cen=np.mean(tr(xyz),axis=0); dist=np.linalg.norm(cen-rc)
            # contacts of transformed ligand to transformed protein of this structure
            pr=A[(A.group_PDB=='ATOM')&(A.auth_asym_id==ch)]
            pq=tr(np.vstack(pr.coord.values))
            h=set(pr.iloc[j].auth_seq_id for inds in cKDTree(pq).query_ball_point(tr(xyz),4.0) for j in inds)
            h={int(float(x)) for x in h}
            jac=len(h&hit)/len(h|hit) if h|hit else 0
            print(f'{pdb:6s} {lig+" ch"+ch:42s} {len(common):7d} {rms:8.2f} {dist:15.2f} {jac:15.2f}')
            rows.append((pdb,lig,ch,len(common),rms,dist,jac))
pd.DataFrame(rows,columns=['pdb','ligand','chain','n_CA','CA_rmsd','centroid_dist','contact_jaccard']).to_csv(f'{T}/tnik_structural_alignment.csv',index=False)

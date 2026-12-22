import pathlib, json
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, hypergeom, fisher_exact
from scipy.spatial import cKDTree
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.Structure import Structure
from Bio.PDB.Model import Model
from Bio.PDB.Chain import Chain
from Bio.PDB.Residue import Residue
from Bio.PDB.Atom import Atom
from Bio.PDB.SASA import ShrakeRupley
from Bio import SeqIO

base=pathlib.Path('/app/data'); out=pathlib.Path('/app/analysis/structure_results')
seq=str(SeqIO.read(base/'P06280.fasta','fasta').seq)
AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
MAXASA={'A':129.0,'R':274.0,'N':195.0,'D':193.0,'C':167.0,'Q':225.0,'E':223.0,'G':104.0,'H':224.0,'I':197.0,'L':201.0,'K':236.0,'M':224.0,'F':240.0,'P':159.0,'S':155.0,'T':172.0,'W':285.0,'Y':263.0,'V':174.0}

def xyz(df): return df[['Cartn_x','Cartn_y','Cartn_z']].to_numpy(float)
def dist(A,B): return np.sqrt(((A[:,None,:]-B[None,:,:])**2).sum(2))
d=MMCIF2Dict(base/'pdb_cif'/'3S5Y.cif')
fields=['group_PDB','label_atom_id','label_alt_id','label_comp_id','label_asym_id','auth_asym_id','auth_seq_id','type_symbol','Cartn_x','Cartn_y','Cartn_z','occupancy','B_iso_or_equiv','pdbx_PDB_model_num']
a=pd.DataFrame({k:d['_atom_site.'+k] for k in fields})
a=a[(a.pdbx_PDB_model_num=='1')&(a.label_alt_id.isin(['.','?','A']))].copy()
for c in ['Cartn_x','Cartn_y','Cartn_z','occupancy','B_iso_or_equiv','auth_seq_id']: a[c]=pd.to_numeric(a[c],errors='coerce')
a=a[(~a.type_symbol.isin(['H','D']))&a.Cartn_x.notna()].reset_index(drop=True)
prot=a[(a.group_PDB=='ATOM')&(a.auth_asym_id=='A')].copy()
lig=a[(a.group_PDB=='HETATM')&(a.label_comp_id=='DGJ')&(a.auth_asym_id=='A')].copy()
X=xyz(lig)
cat170=prot[(prot.auth_seq_id==170)&(prot.label_atom_id.isin(['OD1','OD2']))]
cat231=prot[(prot.auth_seq_id==231)&(prot.label_atom_id.isin(['OD1','OD2']))]
# SASA on isolated monomer, and structure for atom coordinates
st=Structure('s'); md=Model(0); st.add(md); ch=Chain('A'); md.add(ch); serial=1
residue_objs={}
for (pos,comp),g in prot.groupby(['auth_seq_id','label_comp_id'],sort=True):
    r=Residue((' ',int(pos),' '),comp,comp); ch.add(r); residue_objs[int(pos)]=r
    for _,at in g.iterrows():
        r.add(Atom(at.label_atom_id,xyz(pd.DataFrame([at]))[0],float(at.B_iso_or_equiv),float(at.occupancy),' ',at.label_atom_id,serial,element=at.type_symbol)); serial+=1
sr=ShrakeRupley(probe_radius=1.40,n_points=960); sr.compute(st,level='R')
# residue-level features
coords=np.vstack([xyz(prot)])
tree=cKDTree(coords)
features=[]
for pos,r in residue_objs.items():
    g=prot[prot.auth_seq_id==pos]; Y=xyz(g); inds=np.array(g.index)
    # unique residue neighbors with any heavy atom <=5 A, excluding same residue
    neighbor_atoms=tree.query_ball_point(Y,5.0)
    neigh=set()
    for arr in neighbor_atoms:
        for idx in arr:
            p=int(a.iloc[idx].auth_seq_id)
            if p!=pos and a.iloc[idx].group_PDB=='ATOM': neigh.add(p)
    sasa=r.sasa; aa1=AA3.get(r.get_resname(),'X')
    features.append(dict(pos=pos,res=r.get_resname(),aa=aa1,SASA=sasa,RSA=sasa/MAXASA.get(aa1,np.nan),
        min_dist_DGJ=float(dist(Y,X).min()),min_dist_D170side=float(dist(Y,xyz(cat170)).min()),
        min_dist_D231side=float(dist(Y,xyz(cat231)).min()),neighbor_residues_5A=len(neigh),
        mean_B=float(g.B_iso_or_equiv.mean())))
feat=pd.DataFrame(features).sort_values('pos'); feat.to_csv(out/'residue_structure_features.tsv',sep='\t',index=False)
extended=set(pd.read_csv(out/'pocket_residues.tsv',sep='\t').pos.astype(int))
first=set(pd.read_csv(out/'dgj_consensus_contacts.tsv',sep='\t').query('copies_4A>=3').pos.astype(int))
feat['extended_pocket']=feat.pos.isin(extended); feat['first_shell']=feat.pos.isin(first)
feat['buried_RSA_lt_0p2']=feat.RSA<0.2

cv=pd.read_csv(base/'clinvar_gla_missense.tsv',sep='\t')
cv=cv[(cv.ref_matches_uniprot==True)&(cv.pos.between(32,429))].copy()
cv['pos']=cv.pos.astype(int)
plp=cv[(cv.category=='P/LP')&cv.traits.str.contains('Fabry disease',case=False,na=False)]
vus=cv[(cv.category=='VUS')&cv.traits.str.contains('Fabry disease',case=False,na=False)]
blb=cv[(cv.category=='B/LB')]
def unique_positions(df): return set(df.pos)&set(feat.pos)
P=unique_positions(plp); V=unique_positions(vus); B=unique_positions(blb); ALL=set(feat.pos)
print('ClinVar simple missense, UniProt-verified:',len(cv),'Fabry P/LP records',len(plp),'unique resolved positions',len(P),'Fabry VUS records',len(vus),'unique resolved positions',len(V),'B/LB records',len(blb),'unique resolved positions',len(B))
fm=feat.set_index('pos')
summary=[]
for name,positions in [('Fabry P/LP',P),('Fabry VUS',V),('B/LB',B),('all resolved',ALL)]:
    f=fm.loc[sorted(positions)]
    summary.append(dict(group=name,n_positions=len(positions),median_RSA=f.RSA.median(),fraction_buried=f.buried_RSA_lt_0p2.mean(),
        median_min_dist_DGJ=f.min_dist_DGJ.median(),fraction_first_shell=f.first_shell.mean(),fraction_extended_pocket=f.extended_pocket.mean(),
        median_neighbor_residues=f.neighbor_residues_5A.median(),median_B=f.mean_B.median()))
summ=pd.DataFrame(summary); summ.to_csv(out/'variant_group_structure_summary.tsv',sep='\t',index=False)
print('\nStructural distributions by variant group:'); print(summ.to_string(index=False))
# statistical tests: P/LP vs VUS and all-residue background
tests=[]
for metric in ['RSA','min_dist_DGJ','min_dist_D170side','min_dist_D231side','neighbor_residues_5A','mean_B']:
    for ctrl_name,C in [('VUS',V),('all resolved',ALL)]:
        A=fm.loc[sorted(P),metric].to_numpy(float); Bc=fm.loc[sorted(C),metric].to_numpy(float)
        u,p=mannwhitneyu(A,Bc,alternative='two-sided')
        tests.append(dict(metric=metric,control=ctrl_name,P_LP_median=np.median(A),control_median=np.median(Bc),mannwhitney_U=u,p=p))
    # hypergeometric for active-site enrichment
for pocket_name,K in [('first_shell',set(fm[fm.first_shell].index)),('extended_pocket',set(fm[fm.extended_pocket].index)),('buried',set(fm[fm.buried_RSA_lt_0p2].index))]:
    k=len(P&K); N=len(ALL); n=len(P); nK=len(K)
    tests.append(dict(metric=pocket_name,control='all resolved',P_LP_median=k/n,control_median=nK/N,mannwhitney_U=np.nan,p=hypergeom.sf(k-1,N,nK,n)))
t=pd.DataFrame(tests); t.to_csv(out/'variant_structure_tests.tsv',sep='\t',index=False)
print('\nExploratory structure-enrichment tests:'); print(t.to_string(index=False))
# representative variants used in cell/animal perturbation assays
for label,pos,alt in [('R301Q',301,'Q'),('R301G',301,'G'),('N215S',215,'S'),('D170A(DGJ D170A structure)',170,'A'),('D231Y',231,'Y')]:
    if pos in fm.index:
        r=fm.loc[pos]
        print(f"{label}: pos {pos} wild-type {r.aa}, RSA={r.RSA:.3f}, min_dist_DGJ={r.min_dist_DGJ:.2f} A, D170side={r.min_dist_D170side:.2f}, D231side={r.min_dist_D231side:.2f}, neighbors={r.neighbor_residues_5A}, first_shell={r.first_shell}")
# list P/LP variants in first-shell and extended pocket
cols=['uid','HGVS_p','significance','review_status','scv_count','pos','ref','alt']
sel=plp[plp.pos.isin(first|extended)][cols].drop_duplicates(['HGVS_p','pos']).sort_values('pos')
sel.to_csv(out/'plp_missense_in_dgj_pocket.tsv',sep='\t',index=False)
print('\nP/LP missense records in DGJ pocket:',len(sel),'unique positions',sel.pos.nunique()); print(sel.to_string(index=False))

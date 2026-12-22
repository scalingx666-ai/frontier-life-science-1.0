import json, itertools, pathlib
import numpy as np, pandas as pd
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.Structure import Structure
from Bio.PDB.Model import Model
from Bio.PDB.Chain import Chain
from Bio.PDB.Residue import Residue
from Bio.PDB.Atom import Atom
from Bio.PDB.SASA import ShrakeRupley
from Bio import SeqIO

base=pathlib.Path('/app/data'); out=pathlib.Path('/app/analysis/structure_results'); out.mkdir(exist_ok=True)
seq=str(SeqIO.read(base/'P06280.fasta','fasta').seq)
AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
CRYSTAL={'HOH','NAG','SO4','EDO','ACY','ACT','2PE','GOL','PEG','P6G','MAN','BMA','FUC','XYP','GLC','TAM','MLI','CIT','CA','CL','MG','NA'}

def cif_atoms(pdb):
    d=MMCIF2Dict(base/'pdb_cif'/f'{pdb}.cif')
    fields=['group_PDB','label_atom_id','label_alt_id','label_comp_id','label_asym_id','auth_asym_id','auth_seq_id','label_seq_id','type_symbol','Cartn_x','Cartn_y','Cartn_z','occupancy','B_iso_or_equiv','pdbx_PDB_model_num']
    df=pd.DataFrame({k:d['_atom_site.'+k] for k in fields})
    df=df[(df.pdbx_PDB_model_num=='1')&(df.label_alt_id.isin(['.','?','A']))].copy()
    for c in ['Cartn_x','Cartn_y','Cartn_z','occupancy','B_iso_or_equiv','auth_seq_id']:
        df[c]=pd.to_numeric(df[c],errors='coerce')
    return df[(~df.type_symbol.isin(['H','D']))&df.Cartn_x.notna()].reset_index(drop=True)

def xyz(df): return df[['Cartn_x','Cartn_y','Cartn_z']].to_numpy(float)
def dist(A,B): return np.sqrt(((A[:,None,:]-B[None,:,:])**2).sum(2))
def aa(comp): return AA3.get(comp,'X')

entries=json.load(open(base/'rcsb_entries_graphql.json'))['data']['entries']
np_map={e['rcsb_id']: sorted({n['pdbx_entity_nonpoly']['comp_id'] for n in (e['nonpolymer_entities'] or [])}) for e in entries}
res_map={e['rcsb_id']:(e['rcsb_entry_info']['resolution_combined'] or [None])[0] for e in entries}
gla_entries={e['rcsb_id'] for e in entries if any('P06280' in (p['rcsb_polymer_entity_container_identifiers']['uniprot_ids'] or []) for p in e['polymer_entities'])}
atoms={p:cif_atoms(p) for p in np_map}

# detect mutations relative to UniProt P06280 and verify author numbering
mutations={}; verification=[]
for p,a in atoms.items():
    prot=a[(a.group_PDB=='ATOM')&(a.auth_asym_id=='A')].drop_duplicates('auth_seq_id').sort_values('auth_seq_id')
    bad=[(int(s),seq[int(s)-1],aa(c)) for c,s in zip(prot.label_comp_id,prot.auth_seq_id) if pd.notna(s) and 1<=int(s)<=len(seq) and aa(c)!=seq[int(s)-1]]
    mutations[p]=bad
    good=len(prot)-len(bad)
    verification.append(dict(PDB=p,is_GLA=p in gla_entries,residues=len(prot),matches=good,mutations=';'.join(f'{r}{n}{v}' for n,r,v in bad)))
ver=pd.DataFrame(verification); ver.to_csv(out/'numbering_and_mutations.tsv',sep='\t',index=False)
print('UniProt numbering check: total residues',ver.residues.sum(),'matches',ver.matches.sum(),'mismatches',(ver.residues-ver.matches).sum())
print('GLA entries',len(gla_entries),'engineered sequence differences:'); print(ver[ver.mutations!=''][['PDB','is_GLA','mutations']].to_string(index=False))

# identify active-site ligands by distance of nonpolymer entity atoms to catalytic Asp side chains
lig_inventory=[]
for p,a in atoms.items():
    for chain in ['A','B']:
        prot=a[(a.group_PDB=='ATOM')&(a.auth_asym_id==chain)]
        cat=prot[((prot.auth_seq_id==170)|(prot.auth_seq_id==231))&(prot.label_atom_id.isin(['OD1','OD2']))]
        if cat.empty: continue
        het=a[(a.group_PDB=='HETATM')&(a.label_comp_id.isin(np_map[p]))&(a.label_comp_id!='HOH')]
        if het.empty: found=[]; mind={}
        else:
            D=dist(xyz(cat),xyz(het)); mind={c:float(D[:,het.label_comp_id.values==c].min()) for c in sorted(het.label_comp_id.unique())}
            found=[f'{c}:{v:.2f}' for c,v in mind.items() if v<=5.0 and c not in CRYSTAL]
        lig_inventory.append(dict(PDB=p,chain=chain,resolution=res_map[p],is_GLA=p in gla_entries,
            mutations=';'.join(f'{r}{n}{v}' for n,r,v in mutations[p]),active_ligands=';'.join(found),
            DGJ='DGJ' in ';'.join(found),apo=len(found)==0))
lig=pd.DataFrame(lig_inventory); lig.to_csv(out/'active_site_ligand_inventory.tsv',sep='\t',index=False)
print('\nDGJ-bound chains:'); print(lig[lig.DGJ][['PDB','chain','resolution','mutations','active_ligands']].to_string(index=False))
print('\nNo active-site ligand chains:'); print(lig[lig.apo][['PDB','chain','resolution','is_GLA','mutations']].to_string(index=False))

# direct DGJ contacts in four crystallographic copies
contact_rows=[]; copy_info=[]
for p in ['3S5Y','3TV8']:
    a=atoms[p]
    for lc in ['A','B']:
        ligdf=a[(a.group_PDB=='HETATM')&(a.label_comp_id=='DGJ')&(a.auth_asym_id==lc)]
        if ligdf.empty: continue
        X=xyz(ligdf); centroid=X.mean(0)
        prot=a[(a.group_PDB=='ATOM')&(a.auth_asym_id.isin(['A','B']))]
        Y=xyz(prot); D=dist(X,Y)
        for ii,(idx,la) in enumerate(ligdf.iterrows()):
            for j in np.where(D[ii]<=6.0)[0]:
                pr=prot.iloc[j]
                contact_rows.append(dict(PDB=p,lig_chain=lc,lig_atom=la.label_atom_id,lig_element=la.type_symbol,
                    protein_chain=pr.auth_asym_id,pos=int(pr.auth_seq_id),res=pr.label_comp_id,protein_atom=pr.label_atom_id,
                    protein_element=pr.type_symbol,distance=float(D[ii,j]),same_chain=pr.auth_asym_id==lc,
                    polar=(la.type_symbol in ('N','O')) and (pr.type_symbol in ('N','O'))))
        own=prot[prot.auth_asym_id==lc]; catd={}
        for pos in [170,231]:
            residue=own[own.auth_seq_id==pos]; comp=residue.label_comp_id.iloc[0]
            side=residue[residue.label_atom_id.isin(['OD1','OD2'])]
            if side.empty: side=residue
            catd[f'{aa(comp)}{pos}']=float(dist(X,xyz(side)).min())
        copy_info.append(dict(PDB=p,lig_chain=lc,n_lig_atoms=len(X),mutation=';'.join(f'{r}{n}{v}' for n,r,v in mutations[p]),**catd))
contacts=pd.DataFrame(contact_rows); contacts.to_csv(out/'dgj_contacts_6A.tsv',sep='\t',index=False)
ci=pd.DataFrame(copy_info); ci.to_csv(out/'dgj_copy_catalytic_distances.tsv',sep='\t',index=False)
catcols=[c for c in ci.columns if c[-3:].isdigit()]
print('\nDGJ catalytic heavy-atom distances (Å):'); print(ci[['PDB','lig_chain','mutation']+[c for c in ci.columns if c.endswith('170') or c.endswith('231')]].to_string(index=False))
first=contacts[(contacts.distance<=4.0)&contacts.same_chain]
consensus=[]
for (pos,res),g in first.groupby(['pos','res'],sort=True):
    copies=g.groupby(['PDB','lig_chain']).ngroups
    polar=contacts[(contacts.distance<=3.5)&contacts.polar&contacts.same_chain&(contacts.pos==pos)]
    pcopies=polar.groupby(['PDB','lig_chain']).ngroups if len(polar) else 0
    consensus.append(dict(pos=int(pos),res=res,copies_4A=copies,min_distance=float(g.distance.min()),copies_polar_3p5=pcopies,min_polar_distance=float(polar.distance.min()) if len(polar) else None))
cons=pd.DataFrame(consensus).sort_values('pos'); cons.to_csv(out/'dgj_consensus_contacts.tsv',sep='\t',index=False)
print('\nFirst-shell consensus residues (own chain, <=4 A):'); print(cons.to_string(index=False))
print('Partner-chain <=4 A contacts:',len(contacts[(contacts.distance<=4.0)&(~contacts.same_chain)]))

# geometric solvent burial of DGJ (Shrake-Rupley on experimental coordinates)
def build_structure(p,chain_lig,include_protein=True):
    a=atoms[p]; st=Structure('s'); md=Model(0); st.add(md); serial=1
    if include_protein:
        for ch in ['A','B']:
            pr=a[(a.group_PDB=='ATOM')&(a.auth_asym_id==ch)]
            if pr.empty: continue
            c=Chain(ch); md.add(c)
            for (s,comp),g in pr.groupby(['auth_seq_id','label_comp_id'],sort=True):
                r=Residue((' ',int(s),' '),comp,comp); c.add(r)
                for _,at in g.iterrows():
                    r.add(Atom(at.label_atom_id,xyz(pd.DataFrame([at]))[0],float(at.B_iso_or_equiv),float(at.occupancy),' ',at.label_atom_id,serial,element=at.type_symbol)); serial+=1
    la=a[(a.group_PDB=='HETATM')&(a.label_comp_id=='DGJ')&(a.auth_asym_id==chain_lig)]
    c=Chain('L'); md.add(c); r=Residue(('H_DGJ',int(la.auth_seq_id.iloc[0]),' '),'DGJ','DGJ'); c.add(r)
    for _,at in la.iterrows():
        r.add(Atom(at.label_atom_id,xyz(pd.DataFrame([at]))[0],float(at.B_iso_or_equiv),float(at.occupancy),' ',at.label_atom_id,serial,element=at.type_symbol)); serial+=1
    return st,r
sr=ShrakeRupley(probe_radius=1.40,n_points=960); burial=[]
for p,lc in [('3S5Y','A'),('3S5Y','B'),('3TV8','A'),('3TV8','B')]:
    st,res=build_structure(p,lc,True); sr.compute(st,level='A'); complex_sasa=sum(at.sasa for at in res)
    st2,res2=build_structure(p,lc,False); sr.compute(st2,level='A'); alone_sasa=sum(at.sasa for at in res2)
    burial.append(dict(PDB=p,chain=lc,alone_SASA=alone_sasa,complex_SASA=complex_sasa,buried_fraction=1-complex_sasa/alone_sasa))
bur=pd.DataFrame(burial); bur.to_csv(out/'dgj_sasa_burial.tsv',sep='\t',index=False)
print('\nDGJ geometric solvent burial:'); print(bur.to_string(index=False))

# state assignment (separating wild type, catalytic mutants, and unrelated structure)
def state(p,ch):
    row=lig[(lig.PDB==p)&(lig.chain==ch)]
    if row.empty: return 'excluded'
    row=row.iloc[0]
    if p not in gla_entries: return 'nonGLA'
    mut=';'.join(f'{r}{n}{v}' for n,r,v in mutations[p])
    if mut=='D170A': return 'D170A_DGJ' if row.DGJ else ('D170A_other' if not row.apo else 'D170A_apo')
    if mut: return 'mutant_other'
    if row.DGJ: return 'WT_DGJ'
    if row.apo: return 'WT_apo'
    return 'WT_other_ligand'

# align all monomer chains onto one wild-type DGJ-bound chain using common C-alpha positions
def kabsch(moving,target):
    mc=moving.mean(0); tc=target.mean(0); P=moving-mc; Q=target-tc
    U,S,Vt=np.linalg.svd(P.T@Q); R=U@Vt
    if np.linalg.det(R)<0:
        U[:,-1]*=-1; R=U@Vt
    return R,tc-mc@R
chains={}
for p,a in atoms.items():
    for ch in ['A','B']:
        pr=a[(a.group_PDB=='ATOM')&(a.auth_asym_id==ch)&(a.label_atom_id=='CA')].drop_duplicates('auth_seq_id')
        if len(pr)<300: continue
        coords={int(r.auth_seq_id):xyz(pd.DataFrame([r]))[0] for _,r in pr.iterrows()}
        side={}
        sp=a[(a.group_PDB=='ATOM')&(a.auth_asym_id==ch)&(~a.label_atom_id.isin(['N','CA','C','O']))]
        for pos,g in sp.groupby('auth_seq_id'):
            if int(pos) in coords: side[int(pos)]=xyz(g).mean(0)-coords[int(pos)]
        chains[(p,ch)]=dict(coords=coords,side=side,state=state(p,ch),resolution=res_map[p])
ref=chains[('3S5Y','A')]['coords']
for key,c in chains.items():
    positions=sorted(set(c['coords'])&set(ref))
    target=np.array([ref[p] for p in positions]); moving=np.array([c['coords'][p] for p in positions])
    R,t=kabsch(moving,target); c['R']=R; c['t']=t; c['aligned']={p:(c['coords'][p]@R+t) for p in c['coords']}
    c['global_rmsd']=float(np.sqrt(((moving@R+t-target)**2).sum(1).mean()))
pocket=set(cons[cons.copies_4A>=3].pos.astype(int))
extended=set()
for pos,g in contacts[(contacts.distance<=6)&contacts.same_chain].groupby('pos'):
    if g.groupby(['PDB','lig_chain']).ngroups>=3: extended.add(int(pos))
print('\nfirst-shell / extended pocket residue counts',len(pocket),len(extended))
pd.DataFrame({'pos':sorted(extended),'first_shell':[p in pocket for p in sorted(extended)]}).to_csv(out/'pocket_residues.tsv',sep='\t',index=False)

def rmsd_between(c1,c2,positions=None):
    pos=sorted(set(c1['aligned'])&set(c2['aligned'])) if positions is None else sorted(set(positions)&set(c1['aligned'])&set(c2['aligned']))
    A=np.array([c1['aligned'][p] for p in pos]); B=np.array([c2['aligned'][p] for p in pos])
    return float(np.sqrt(((A-B)**2).sum(1).mean())),len(pos)
pairs=[]
for st in sorted({c['state'] for c in chains.values()}):
    keys=[k for k,c in chains.items() if c['state']==st]
    for k1,k2 in itertools.combinations(keys,2):
        for subset,poss in [('global',None),('extended_pocket',extended),('first_shell',pocket)]:
            r,n=rmsd_between(chains[k1],chains[k2],poss)
            pairs.append(dict(state=st,subset=subset,pair=f'{k1[0]}:{k1[1]}|{k2[0]}:{k2[1]}',rmsd=r,n=n))
pairdf=pd.DataFrame(pairs); pairdf.to_csv(out/'within_state_rmsd.tsv',sep='\t',index=False)
print('\nWithin-state aligned C-alpha RMSD (Å):'); print(pairdf.groupby(['state','subset']).rmsd.agg(['mean','median','max','count']).to_string())
means={}
for st in sorted({c['state'] for c in chains.values()}):
    ks=[k for k,c in chains.items() if c['state']==st]
    if not ks: continue
    positions=sorted(set.intersection(*[set(chains[k]['aligned']) for k in ks]))
    means[st]={p:np.mean([chains[k]['aligned'][p] for k in ks],axis=0) for p in positions}
comparisons=[]
for s1,s2 in [('WT_apo','WT_DGJ'),('D170A_apo','D170A_DGJ'),('WT_apo','D170A_apo'),('WT_DGJ','D170A_DGJ'),('WT_apo','WT_other_ligand'),('WT_apo','mutant_other')]:
    if s1 not in means or s2 not in means: continue
    for subset,poss in [('global',None),('extended_pocket',extended),('first_shell',pocket)]:
        pos=sorted(set(means[s1])&set(means[s2])) if poss is None else sorted(set(poss)&set(means[s1])&set(means[s2]))
        A=np.array([means[s1][p] for p in pos]); B=np.array([means[s2][p] for p in pos])
        comparisons.append(dict(group1=s1,group2=s2,subset=subset,rmsd=float(np.sqrt(((A-B)**2).sum(1).mean())),n=len(pos)))
comp=pd.DataFrame(comparisons); comp.to_csv(out/'between_state_mean_rmsd.tsv',sep='\t',index=False)
print('\nBetween-state mean-coordinate RMSD (Å):'); print(comp.to_string(index=False))
displ=[]
for p in sorted(set(means['WT_apo'])&set(means['WT_DGJ'])):
    val=float(np.linalg.norm(means['WT_DGJ'][p]-means['WT_apo'][p]))
    displ.append(dict(pos=p,displacement=val,first_shell=p in pocket,extended_pocket=p in extended))
disp=pd.DataFrame(displ); disp.to_csv(out/'wt_apo_dgj_per_residue_displacement.tsv',sep='\t',index=False)
print('\nTop 12 WT apo-DGJ mean C-alpha displacements:'); print(disp.nlargest(12,'displacement').to_string(index=False))
print('mean displacement first shell / extended / whole',disp[disp.first_shell].displacement.mean(),disp[disp.extended_pocket].displacement.mean(),disp.displacement.mean())
# dimer orientation
dimer=[]
for p in np_map:
    if (p,'A') not in chains or (p,'B') not in chains: continue
    c=chains[(p,'A')]; b=chains[(p,'B')]; rB=chains[('3S5Y','B')]
    pos=sorted(set(b['coords'])&set(rB['coords']))
    moved=np.array([b['coords'][q]@c['R']+c['t'] for q in pos]); target=np.array([rB['coords'][q] for q in pos])
    dimer.append(dict(PDB=p,state=c['state'],resolution=c['resolution'],dimer_B_rmsd=float(np.sqrt(((moved-target)**2).sum(1).mean())),n=len(pos)))
dim=pd.DataFrame(dimer); dim.to_csv(out/'dimer_orientation.tsv',sep='\t',index=False)
print('\nDimer orientation (B-chain RMSD after A-chain alignment):'); print(dim.groupby('state').dimer_B_rmsd.agg(['mean','median','max','count']).to_string())
# B factors
bf=[]
for (p,ch),c in chains.items():
    a=atoms[p]; pr=a[(a.group_PDB=='ATOM')&(a.auth_asym_id==ch)&(a.label_atom_id=='CA')]
    bf.append(dict(PDB=p,chain=ch,state=c['state'],resolution=c['resolution'],mean_CA_B=float(pr.B_iso_or_equiv.mean()),pocket_CA_B=float(pr[pr.auth_seq_id.isin(pocket)].B_iso_or_equiv.mean())))
bdf=pd.DataFrame(bf); bdf.to_csv(out/'bfactor_summary.tsv',sep='\t',index=False)
print('\nC-alpha B factors:'); print(bdf.groupby('state')[['mean_CA_B','pocket_CA_B','resolution']].mean().to_string())

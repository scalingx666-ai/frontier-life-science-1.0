"""Measured DX-2930 (lanadelumab) Fab / human plasma kallikrein interface from X-ray coordinates.

Uses 4OGY (2.1 A; 2 complexes/ASU), 4OGX (2.4 A; 1 complex) and 4PUB (free Fab, 1.75 A).
Writes tables/interface_summary.tsv, tables/interface_residues.tsv, tables/interface_pairs.tsv,
        tables/fab_sequences.tsv, tables/active_site_proximity.tsv
"""
import os, json, itertools
import numpy as np, pandas as pd, gemmi
from scipy.spatial import cKDTree
from scipy.stats import binomtest
from structure_utils import atoms,chain,subset,sasa,contacts,rmsd

D='/app/analysis/data'; T='/app/analysis/tables'
# IMGT CDR residue sets from SAbDab2 numbering of 4OGY (tables/sabdab_imgt_numbering.tsv)
_num=pd.read_csv(T+'/sabdab_imgt_numbering.tsv',sep='\t')
CDR={}
for c in ['H','L']:
    q=_num[(_num.chain==c)&(_num.region!='framework')]
    for reg,grp in q.groupby('region'):
        for cc in (['H','M'] if c=='H' else ['L','N']):
            CDR.setdefault(cc,{})[reg]=set(grp.linear_resnum.dropna().astype(int))
def cdr_of(c,n):
    for reg,nums in CDR.get(c,{}).items():
        if int(n) in nums: return reg
    return 'framework'

def load(pdb):
    st=gemmi.read_structure(f'{D}/{pdb}.cif'); st.setup_entities(); st.remove_hydrogens(); st.remove_waters()
    return st

def polyseq_from_cif(pdb):
    import re
    txt=open(f'{D}/{pdb}.cif').read()
    return [b.strip().replace('\n','').strip(';').strip() for b in re.findall(r';\s*\n(.*?)\n;',txt.split('_entity_poly.pdbx_seq_one_letter_code_can')[1],re.S)[:3]]

COMPLEXES=[('4OGX','4OGX_1',['A'],['H','L']),
           ('4OGY','4OGY_1',['A'],['H','L']),
           ('4OGY','4OGY_2',['B'],['M','N'])]
TRIAD=(434,483,578); S1=572

summary=[]; resrows=[]; pairrows=[]; proxrows=[]
for pdb,name,ag,fab in COMPLEXES:
    st=load(pdb); d=atoms(st,chains=ag+fab)
    A=subset(d,np.isin(d['chain'],ag)); F=subset(d,np.isin(d['chain'],fab))
    ia,ib,dist=contacts(A,F,4.0)
    # residue-level contacts
    ar=list(zip(A['resnum'][ia],A['aa'][ia])); fr=list(zip(F['chain'][ib],F['resnum'][ib],F['aa'][ib]))
    ep=sorted(set(ar)); pa=sorted(set(fr))
    # buried surface area
    sa=sasa(A,480); sf=sasa(F,480); sc=sasa(d,480)
    nA=len(A['xyz']); nF=len(F['xyz'])
    # sasa(d) preserves ordering of atoms() => antigen chains first then Fab chains? enforce via index map
    # recompute explicitly in fixed order
    bsa=(sa.sum()+sf.sum()-sc.sum())/2
    aBSA=(sa.sum()-sc[:nA].sum()); fBSA=(sf.sum()-sc[nA:].sum())
    # H-bonds (N/O donor-acceptor < 3.5 A)
    hb=(dist<3.5)&np.isin(A['element'][ia],['N','O'])&np.isin(F['element'][ib],['N','O'])
    # salt bridges
    posA=np.isin(A['resname'][ia],['ARG','LYS','HIS']); negA=np.isin(A['resname'][ia],['ASP','GLU'])
    posF=np.isin(F['resname'][ib],['ARG','LYS','HIS']); negF=np.isin(F['resname'][ib],['ASP','GLU'])
    salt=(dist<4.0)&((posA&negF)|(negA&posF))
    # CDR contribution to contacts
    cdrs=[cdr_of(F['chain'][x],F['resnum'][x]) for x in ib]
    npairs_by_cdr=pd.Series(cdrs).value_counts().to_dict()
    cdr_frac=np.mean([c!='framework' for c in cdrs])
    # catalytic triad / S1 pocket distances to Fab
    mind={}
    for label,resnum in [('His434',434),('Asp483',483),('Ser578',578),('Asp572_S1',572)]:
        sel=np.isin(A['resnum'],[resnum])
        t=cKDTree(F['xyz']); dd,_=t.query(A['xyz'][sel]); mind[label]=float(dd.min())
    ser=A['xyz'][(A['resnum']==578)&(A['atom']=='OG')][0]
    # surface epitope proximity test: fraction of surface antigen residues within 12 A of Ser578 OG
    surf=np.where(sa>10)[0]
    surfres=sorted(set(A['resnum'][surf]))
    dser=np.linalg.norm(A['xyz']-ser,axis=1)
    close=lambda nums: np.mean([dser[(A['resnum']==n)].min()<12 for n in nums])
    epfrac=close([r[0] for r in ep])
    allfrac=close(surfres)
    p=binomtest(int(round(epfrac*len(ep))),len(ep),allfrac,alternative='greater').pvalue
    proxrows.append(dict(complex=name,n_surface_residues=len(surfres),n_epitope=len(ep),
                         frac_surface_within12A=allfrac,frac_epitope_within12A=epfrac,binomial_p=p,
                         **mind))
    summary.append(dict(complex=name,pdb=pdb,resolution={'4OGX':2.4,'4OGY':2.1}[pdb],
        n_atom_pairs=int((dist<4.0).sum()),n_hbonds=int(hb.sum()),n_salt_bridges=int(salt.sum()),
        n_epitope_residues=len(ep),n_paratope_residues=len(pa),
        epitope=','.join(f'{a}{n}' for n,a in ep),
        paratope=','.join(f'{c}:{a}{n}' for c,n,a in pa),
        BSA_total=round(bsa,1),BSA_antigen=round(aBSA,1),BSA_fab=round(fBSA,1),
        cdr_contact_fraction=round(cdr_frac,3),**{f'pairs_{k}':v for k,v in npairs_by_cdr.items()}))
    # per-residue table
    for n,a in ep:
        m=np.array([x[0]==n for x in ar])
        resrows.append(dict(complex=name,role='epitope',chain=ag[0],resnum=n,aa=a,
                            n_atom_contacts=int(m.sum()),min_dist=round(dist[m].min(),2),
                            cdr_partners=','.join(sorted(set(c for c,x in zip(cdrs,m) if x and c!='framework')))))
    for c,n,a in pa:
        m=np.array([(x[0],x[1],x[2])==(c,n,a) for x in fr])
        resrows.append(dict(complex=name,role='paratope',chain=c,resnum=n,aa=a,
                            n_atom_contacts=int(m.sum()),min_dist=round(dist[m].min(),2),
                            cdr_partners=cdr_of(c,n)))
    # H-bond / salt-bridge pairs
    for flag,label in [(hb,'hbond'),(salt,'salt_bridge')]:
        for x,y,dd in zip(ia[flag],ib[flag],dist[flag]):
            pairrows.append(dict(complex=name,kind=label,
                 antigen=f"{A['aa'][x]}{A['resnum'][x]}:{A['atom'][x]}",
                 fab=f"{F['chain'][y]}:{F['aa'][y]}{F['resnum'][y]}:{F['atom'][y]}",
                 cdr=cdr_of(F['chain'][y],F['resnum'][y]),distance=round(dd,2)))

pd.DataFrame(summary).to_csv(T+'/interface_summary.tsv',sep='\t',index=False)
pd.DataFrame(resrows).to_csv(T+'/interface_residues.tsv',sep='\t',index=False)
pd.DataFrame(pairrows).to_csv(T+'/interface_pairs.tsv',sep='\t',index=False)
pd.DataFrame(proxrows).to_csv(T+'/active_site_proximity.tsv',sep='\t',index=False)
print(pd.DataFrame(summary)[['complex','n_atom_pairs','n_hbonds','n_salt_bridges','n_epitope_residues','n_paratope_residues','BSA_total','BSA_antigen','BSA_fab','cdr_contact_fraction']].to_string(index=False))
print(pd.DataFrame(proxrows)[['complex','frac_epitope_within12A','frac_surface_within12A','binomial_p','Ser578','Asp572_S1']].to_string(index=False))
print('common epitope (all 3 copies):',sorted(set.intersection(*[set(s['epitope'].split(',')) for s in summary])))
print('epitope union',len(set.union(*[set(s['epitope'].split(',')) for s in summary])))

# --- sequence identity checks ---
seqs={}
for pdb in ['4OGX','4OGY','4PUB']:
    s=polyseq_from_cif(pdb); seqs[pdb]=s
    print(pdb,[len(x) for x in s])
print('heavy 4OGY==4OGX',seqs['4OGY'][1]==seqs['4OGX'][1],'heavy 4OGY==4PUB',seqs['4OGY'][1]==seqs['4PUB'][0])
print('light 4OGY==4OGX',seqs['4OGY'][2]==seqs['4OGX'][2],'light 4OGY==4PUB',seqs['4OGY'][2]==seqs['4PUB'][1])
u=json.load(open(D+'/uniprot/KLKB1.json')); useq=u['sequence']['value'][390:631]
agseq=seqs['4OGY'][0]
print('antigen seq len',len(agseq),'uniprot 391-631 len',len(useq))
mm=[(391+i,a,b) for i,(a,b) in enumerate(zip(useq,agseq)) if a!=b]
print('antigen vs UniProt mismatches',mm)
pd.DataFrame([dict(name=k,seq=v[i]) for k,v in seqs.items() for i in range(len(v))]).to_csv(T+'/fab_sequences.tsv',sep='\t',index=False)

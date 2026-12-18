from Bio.PDB import MMCIFParser,Superimposer,Polypeptide
from Bio.Align import PairwiseAligner,substitution_matrices
from Bio.Data.IUPACData import protein_letters_3to1
import numpy as np,pandas as pd
p=MMCIFParser(QUIET=True)
def chain(pid,ch):
    s=p.get_structure(pid,f'raw/{pid}.cif')[0][ch]
    return {r.id[1]:(protein_letters_3to1.get(r.resname.capitalize(),'X'),r) for r in s if r.id[0]==' '}
def ligatoms(pid,ch,resname,resnum):
    s=p.get_structure(pid,f'raw/{pid}.cif')[0][ch]
    for r in s:
        if r.resname==resname and r.id[1]==resnum:
            return np.array([a.coord for a in r if a.element!='H']),[a.name for a in r if a.element!='H']
    raise ValueError('ligand missing')
ref=chain('6NZP','A'); lig,lnames=ligatoms('6NZP','A','LB7',901)
al=PairwiseAligner(); al.mode='local'; al.substitution_matrix=substitution_matrices.load('BLOSUM62'); al.open_gap_score=-11; al.extend_gap_score=-1
rk=sorted(ref); rs=''.join(ref[k][0] for k in rk)
out=[]
for pid,ch,label in [('6NZP','B','TYK2 JH2 (self, other chain)'),('4L00','A','JAK1 JH2 apo'),('4L00','B','JAK1 JH2 apo chain B'),('4FVP','A','JAK2 JH2 apo'),('5WIJ','A','JAK2 JH2 + NU6140')]:
    tgt=chain(pid,ch); tk=sorted(tgt); ts=''.join(tgt[k][0] for k in tk)
    a=al.align(rs,ts)[0]
    pairs=[]
    for (s0,s1),(q0,q1) in zip(a.aligned[0],a.aligned[1]):
        for k in range(s1-s0):
            r1,r2=rk[s0+k],tk[q0+k]
            if 'CA' in ref[r1][1] and 'CA' in tgt[r2][1]: pairs.append((r1,r2))
    fixed=[ref[a][1]['CA'] for a,b in pairs]; moving=[tgt[b][1]['CA'] for a,b in pairs]
    si=Superimposer();si.set_atoms(fixed,moving);si.apply([a for r in tgt.values() for a in r[1]])
    # now tgt atoms are in 6NZP-A frame
    pats=[];pinfo=[]
    for n,r in tgt.items():
        for at in r[1]:
            if at.element=='H':continue
            pats.append(at.coord);pinfo.append((n,r[0],at.name,at.element))
    D=np.linalg.norm(lig[:,None,:]-np.array(pats)[None,:,:],axis=2)
    clash=(D<2.5).sum(); contact=(D<4.0).sum()
    ij=np.argwhere(D<2.5); residues=sorted(set((pinfo[j][0],pinfo[j][1]) for j in ij[:,1]))
    # sidechain-only clashes (exclude backbone N,CA,C,O)
    sc=np.array([i for i,x in enumerate(pinfo) if x[2] not in ('N','CA','C','O')]); scc=(D[:,sc]<2.5).sum()
    out.append(dict(label=label,pdb=pid,chain=ch,aligned_CA=len(pairs),CA_RMSD=si.rms,lig_heavy_atoms=len(lig),
                    contacts_4A=int(contact),clashes_2p5A=int(clash),sidechain_clashes=int(scc),clash_residues=str(residues[:20])))
o=pd.DataFrame(out);o.to_csv('tables/pocket_transfer_structural.tsv',sep='\t',index=False)
print(o.to_string(index=False,float_format=lambda x:f'{x:.3f}'))

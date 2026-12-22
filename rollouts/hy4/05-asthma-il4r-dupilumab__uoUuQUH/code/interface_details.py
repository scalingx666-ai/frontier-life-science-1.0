"""Extra quantitative detail on the 6WGL dupilumab/IL4Ra interface."""
import numpy as np
from structure_analysis import get_structure, cdata, merge, contact_residues, allatoms
from scipy.spatial import cKDTree
from Bio.PDB.Polypeptide import protein_letters_3to1_extended
wgl=get_structure('6WGL')
H=cdata(wgl,'A','6H'); L=cdata(wgl,'B','6L'); C=cdata(wgl,'C','6C'); FAB=merge(H,L)
pairs=contact_residues(FAB,C)
aF,_,labsF=allatoms(FAB); aC,_,labsC=allatoms(C)
d,idx=cKDTree(aC).query(aF,k=8,distance_upper_bound=4.5)
nclose=int(np.sum(np.isfinite(d)))
# H-bond-like N/O pairs <=3.5 A
from Bio.PDB import MMCIFParser
P=MMCIFParser(QUIET=True,auth_residues=False)
s=P.get_structure('6WGL','/app/data/raw/6WGL.cif')[0]
def no_atoms(ch):
    out=[]
    for r in s[ch]:
        if r.id[0]!=' ': continue
        for at in r:
            if at.element in ('N','O'): out.append((at.element,at.coord.astype(float)))
    return out
NF=no_atoms('A')+no_atoms('B'); NC=no_atoms('C')
t=cKDTree(np.array([x[1] for x in NC]))
dd,_=t.query(np.array([x[1] for x in NF]),k=4,distance_upper_bound=3.5)
print('interface atom pairs <=4.5 A:',nclose)
print('N/O atom pairs <=3.5 A (H-bond candidates):',int(np.sum(np.isfinite(dd))))
# charged residues in contact
charged={'ASP':'D','GLU':'E','LYS':'K','ARG':'R','HIS':'H'}
lab2res={(cid,r.id[1]):r.resname for cid in ['A','B','C'] for r in s[cid] if r.id[0]==' '}
cp=[]
for (a,b),dist in pairs.items():
    ra,rb=lab2res.get((a[0][-1] if False else ('A' if a[0]=='6H' else 'B'),a[1])),lab2res.get(('C',b[1]))
    if ra in charged and rb in charged: cp.append((a,b,ra,rb,round(dist,2)))
print('charged-charged contact residue pairs:',cp)
# domain location of receptor contact residues
rec={b[1]+25 for a,b in pairs}
print('IL4Ra contact residues (UniProt):',sorted(rec))

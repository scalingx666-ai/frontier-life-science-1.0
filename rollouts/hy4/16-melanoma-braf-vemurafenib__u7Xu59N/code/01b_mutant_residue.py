"""Distances from residue 600 (wild-type Val / mutant Glu) to the vemurafenib site."""
import numpy as np
from Bio.PDB import PDBParser
p = PDBParser(QUIET=True)
AA=set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split())
def ca(st,c): return {r.id[1]: np.array(r['CA'].coord) for r in st[0][c] if r.resname in AA and 'CA' in r}

st = p.get_structure('3OG7','/app/data/3OG7.pdb')
lig = [a.coord for r in st[0]['A'] if r.resname=='032' for a in r if a.element!='H']
g600 = [a.coord for r in st[0]['B'] if r.id[1]==600 and r.resname in AA for a in r if a.element!='H']
print('3OG7: chain B GLU600 atoms', len(g600), 'chain A ligand 032 atoms', len(lig))
d = np.array([[np.linalg.norm(a-b) for b in g600] for a in lig])
print('3OG7 chain B GLU600 to chain A ligand: min distance', round(float(d.min()),2),'A')
# superpose chain B on chain A using shared CA and rotate chain-B Glu600
c1,c2=ca(st,'A'),ca(st,'B');keys=sorted(set(c1)&set(c2))
X=np.array([c1[k] for k in keys]);Y=np.array([c2[k] for k in keys]);Xc,Yc=X-X.mean(0),Y-Y.mean(0)
U,S,Vt=np.linalg.svd(Xc.T@Yc);R=U@Vt
if np.linalg.det(R)<0: U[:,-1]*=-1;R=U@Vt
t=X.mean(0)-Y.mean(0)@R
g2=np.array(g600)@R+t
d2=np.array([[np.linalg.norm(a-b) for b in g2] for a in lig])
print('3OG7 superposition of chains: shared CA',len(keys),'RMSD',round(float(np.sqrt(((Yc@R-Xc)**2).sum(1).mean())),2),
      'GLU600->ligand min distance after superposition',round(float(d2.min()),2),'A')
# 4RZV: residue 600 in same chain as ligand
st2 = p.get_structure('4RZV','/app/data/4RZV.pdb')
for ch in ['A','B']:
    l=[a.coord for r in st2[0][ch] if r.resname=='032' for a in r if a.element!='H']
    g=[a.coord for r in st2[0][ch] if r.id[1]==600 and r.resname in AA for a in r if a.element!='H']
    if l and g:
        dd=np.array([[np.linalg.norm(a-b) for b in g] for a in l])
        print('4RZV chain',ch,'residue',[r.resname for r in st2[0][ch] if r.id[1]==600 and r.resname in AA],
              'min distance to ligand',round(float(dd.min()),2),'A')

import json,numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio import Align
from collections import defaultdict
AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V','MSE':'M','UNK':'X'}
def fasta(a): return ''.join(x.strip() for x in open(f'/app/data/raw/{a}.fasta').read().splitlines()[1:])
H1,H2=fasta('P23219'),fasta('P35354')
al=Align.PairwiseAligner(); al.mode='global'; al.open_gap_score=-10; al.extend_gap_score=-0.5
al.substitution_matrix=Align.substitution_matrices.load('BLOSUM62')
A=al.align(H1,H2)[0]
h1h2={};h2h1={}
for (a1,a2),(b1,b2) in zip(*A.aligned):
    for k in range(a2-a1):
        i,j=a1+k+1,b1+k+1
        h1h2[i]=j; h2h1[j]=i
ident=sum(H1[i-1]==H2[h1h2[i]-1] for i in h1h2)
print(f'human PTGS1/PTGS2 aligned columns={len(h1h2)}, identical={ident} ({ident/len(h1h2)*100:.1f}%)')
for p1 in [120,355,385,434,513,523,530]:
    p2=h1h2.get(p1)
    print(f'  PTGS1 {H1[p1-1]}{p1} <-> PTGS2 {H2[p2-1] if p2 else "-"}{p2}')

def pdb_human_map(p,human):
    d=MMCIF2Dict(f'/app/data/raw/{p}.cif')
    eid=d['_pdbx_poly_seq_scheme.entity_id'][0]
    rr=[(d['_pdbx_poly_seq_scheme.auth_seq_num'][i],d['_pdbx_poly_seq_scheme.mon_id'][i]) for i in range(len(d['_pdbx_poly_seq_scheme.asym_id'])) if d['_pdbx_poly_seq_scheme.entity_id'][i]==eid]
    pdbseq=''.join(AA3.get(x[1],'X') for x in rr)
    B=al.align(human,pdbseq)[0]
    m={}
    for (a1,a2),(b1,b2) in zip(*B.aligned):
        for k in range(a2-a1): m[rr[b1+k][0]]=a1+k+1
    return m,d,rr

res=json.load(open('tables/structure_contacts.json'))
shells={}
for p in res:
    human=H1 if p=='1EQG' else H2
    mp,d,rr=pdb_human_map(p,human)
    L=res[p]['ligands'][0]
    shell={}
    for c in L['contacts']:
        hp=mp.get(str(c['auth_seq']))
        if hp: shell[hp]=(c['res'],human[hp-1],round(c['min_dist'],2))
    shells[p]=shell
    iso='PTGS1' if p=='1EQG' else 'PTGS2'
    print(f'{p} {iso} contact shell (human numbering): '+','.join(f'{v[1]}{k}' for k,v in sorted(shell.items())))

s1=shells['1EQG']
# compare to PTGS2 alignment coordinates
s1_in2={h1h2[k]:v for k,v in s1.items() if k in h1h2}
for p in ['4PH9','4RS0','8ET0']:
    s2=shells[p]
    shared=set(s1_in2)&set(s2)
    diff=[(k,s1_in2[k][1],s2[k][1]) for k in sorted(shared) if s1_in2[k][1]!=s2[k][1]]
    print(f'PTGS1(1EQG,mapped to PTGS2 coords) vs {p}: shared={len(shared)}, PTGS1-only={len(set(s1_in2)-set(s2))}, {p}-only={len(set(s2)-set(s1_in2))}, sequence-different={diff}')
    print('  PTGS1-only:',sorted(set(s1_in2)-set(s2)),' other-only:',sorted(set(s2)-set(s1_in2)))

# pose RMSD after Calpha superposition on shared binding-site residues
def coords(p):
    d=MMCIF2Dict(f'/app/data/raw/{p}.cif')
    keys=['_atom_site.label_asym_id','_atom_site.auth_asym_id','_atom_site.auth_comp_id','_atom_site.auth_seq_id',
          '_atom_site.label_atom_id','_atom_site.type_symbol','_atom_site.Cartn_x','_atom_site.Cartn_y','_atom_site.Cartn_z',
          '_atom_site.label_alt_id','_atom_site.group_PDB']
    cols=[d[k] for k in keys]; rows=list(zip(*cols))
    return rows,res[p]['ligands'][0]['chain']
def ca_lig(p):
    rows,lig=coords(p)
    ca={}
    for r in rows:
        if r[5]=='CA' and r[10]=='ATOM' and r[9] in ('.','A'):
            ca.setdefault((r[1],r[3]),np.array([float(r[6]),float(r[7]),float(r[8])]))
    lats=[np.array([float(r[6]),float(r[7]),float(r[8])]) for r in rows if r[2]=='IBP' and r[0]==lig and r[5]!='H' and r[9] in ('.','A')]
    return ca,np.array(lats),rows,lig
ca1,l1,rows1,lig1=ca_lig('1EQG'); ca2,l2,rows2,lig2=ca_lig('4PH9')
m1,d1,rr1=pdb_human_map('1EQG',H1); m2,d2,rr2=pdb_human_map('4PH9',H2)
# shared human PTGS1 positions mapped to PTGS2
pairs=[]
for k1,v1 in m1.items():
    k2=v1; u1=h1h2.get(k1)
    if u1:
        for kk,vv in m2.items():
            if vv==u1: pairs.append((k1,kk)); break
sel=[]
for k1,k2 in pairs:
    a=[v for key,v in ca1.items() if key[1]==k1]; b=[v for key,v in ca2.items() if key[1]==k2]
    if a and b: sel.append((a[0],b[0]))
print('Calpha pairs for superposition:',len(sel))
X=np.array([x for x,y in sel]); Y=np.array([y for x,y in sel])
# Kabsch
Xc=X-X.mean(0); Yc=Y-Y.mean(0)
U,S,Vt=np.linalg.svd(Xc.T@Yc); dsign=np.linalg.det(U@Vt)
R=U@np.diag([1,1,dsign])@Vt
rms_all=np.sqrt(((Xc@R-Yc)**2).sum(1).mean())
l1t=(l1-X.mean(0))@R+Y.mean(0)
# align ligand atom by name
def names(p,lig):
    rows,_=coords(p)
    return {r[4]:np.array([float(r[6]),float(r[7]),float(r[8])]) for r in rows if r[2]=='IBP' and r[0]==lig and r[5]!='H' and r[9] in ('.','A')}
n1,n2=names('1EQG',lig1),names('4PH9',lig2)
common=sorted(set(n1)&set(n2))
A1=np.array([(n1[k]-X.mean(0))@R+Y.mean(0) for k in common]); A2=np.array([n2[k] for k in common])
print(f'backbone RMSD over {len(sel)} binding-site Calphas: {rms_all:.2f} A; ligand RMSD over {len(common)} matched IBP atoms after superposition: {np.sqrt(((A1-A2)**2).sum(1).mean()):.2f} A')

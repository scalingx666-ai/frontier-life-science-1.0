import numpy as np, json
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
def rows_of(p):
    d=MMCIF2Dict(f'/app/data/raw/{p}.cif')
    keys=['_atom_site.label_asym_id','_atom_site.auth_asym_id','_atom_site.auth_comp_id','_atom_site.auth_seq_id',
          '_atom_site.label_atom_id','_atom_site.type_symbol','_atom_site.Cartn_x','_atom_site.Cartn_y','_atom_site.Cartn_z',
          '_atom_site.label_alt_id','_atom_site.group_PDB','_atom_site.pdbx_PDB_model_num']
    r=list(zip(*[d[k] for k in keys]))
    return [x for x in r if x[11]=='1' and x[9] in ('.','A')]
def ca(rows,chain=None):
    return {x[3]:np.array([float(x[6]),float(x[7]),float(x[8])]) for x in rows if x[4]=='CA' and x[10]=='ATOM' and (chain is None or x[1]==chain)}
def lig(rows,comp,chain=None):
    return np.array([[float(x[6]),float(x[7]),float(x[8])] for x in rows if x[2]==comp and x[5]!='H' and (chain is None or x[0]==chain)])
def kabsch(X,Y):
    Xc=X-X.mean(0);Yc=Y-Y.mean(0);U,S,Vt=np.linalg.svd(Xc.T@Yc)
    R=U@np.diag([1,1,np.linalg.det(U@Vt)])@Vt
    return R,X.mean(0),Y.mean(0)
def compare(ref,sub,ibpchain,subchain):
    A,B=rows_of(ref),rows_of(sub)
    caA,caB=ca(A,chain_of(A,ibpchain)),ca(B,chain_of(B,subchain))
    common=sorted(set(caA)&set(caB),key=lambda x:int(x))
    X=np.array([caA[k] for k in common]);Y=np.array([caB[k] for k in common])
    R,mx,my=kabsch(X,Y)
    rms=np.sqrt((((X-mx)@R+my-Y)**2).sum(1).mean())
    I=lig(A,'IBP',ibpchain); S=lig(B,'ACD')
    It=(I-mx)@R+my
    d=np.linalg.norm(It[:,None,:]-S[None,:,:],axis=2)
    nearA=(d.min(1)<2.0).sum(); nearS=(d.min(0)<2.0).sum()
    print(f'=== {ref} (IBP) vs {sub} (arachidonic acid): {len(common)} common Calphas, CA RMSD={rms:.2f} A')
    print(f'  IBP atoms={len(I)}, ACD atoms={len(S)}, min interatomic distance={d.min():.2f} A; IBP atoms within 2A of ACD={nearA}, ACD atoms within 2A of IBP={nearS}; mean nearest IBP-ACD={d.min(1).mean():.2f} A')
    # contact residue sets
    def contacts(rows,L,chain,comp):
        P=np.array([[float(x[6]),float(x[7]),float(x[8])] for x in rows if x[10]=='ATOM' and x[5]!='H' and x[1]==chain])
        pr=[x for x in rows if x[10]=='ATOM' and x[5]!='H' and x[1]==chain]
        dd=np.linalg.norm(L[:,None,:]-P[None,:,:],axis=2)
        return set((pr[j][2],pr[j][3]) for i,j in zip(*np.where(dd<4.5)))
    cI=contacts(A,I,chain_of(A,ibpchain),'IBP'); cS=contacts(B,S,chain_of(B,subchain),'ACD')
    ci={k[1] for k in cI}; cs={k[1] for k in cS}
    print(f'  IBP contact residues={len(ci)}, AA contact residues={len(cs)}, shared auth numbers={len(ci&cs)}, Jaccard={len(ci&cs)/len(ci|cs):.2f}')
    print('  shared:',','.join(sorted(ci&cs,key=lambda x:int(x))))
def chain_of(rows,lasym): return next(x[1] for x in rows if x[0]==lasym)
compare('1EQG','1DIY','K','J')
compare('4RS0','3HS5','F','G')

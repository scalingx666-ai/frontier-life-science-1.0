import sys,numpy as np,gemmi
from scipy.optimize import linear_sum_assignment
def parse_pdbqt_poses(path):
    poses=[]; cur=None
    for line in open(path):
        if line.startswith('MODEL'): cur=[]
        elif line.startswith('ENDMDL'):
            if cur is not None: poses.append(cur)
            cur=None
        elif cur is not None and line.startswith('ATOM'):
            elem=line[12:16].strip()
            # meeko PDBQT atom type is last field; polar hydrogens have type HD
            typ=line.split()[-1]
            if typ.startswith('H') or elem.upper().startswith('H'): continue
            xyz=[float(line[30+8*i:38+8*i]) for i in range(3)]
            # map AutoDock atom typing first character to element where available
            e=line[77:79].strip() if len(line)>78 else ''
            if not e: e=typ[0]
            e=e.split()[0] if e else typ[0]
            # column 76-78 is original element in RDKit-derived PDBQT; use PDB atom name if clear
            atomname=line[12:16].strip()
            base=''.join([c for c in atomname if c.isalpha()])
            el=base[:1].upper() if base else (e[:1].upper())
            if el=='H': continue
            cur.append((el,np.array(xyz)))
    return poses
def crystal_heavy(pdb,chain_name,lig):
    st=gemmi.read_structure(f'/app/data/pdb/{pdb}.cif'); st.setup_entities(); m=st[0]
    for ch in m:
        if ch.name!=chain_name: continue
        for r in ch:
            if r.name==lig:
                return [(a.element.name.upper(),np.array([a.pos.x,a.pos.y,a.pos.z])) for a in r if a.element.name.upper()!='H']
    raise ValueError('ligand not found')
def rmsd(pose,ref):
    used=0; sq=0.0; n=0
    for el in set(e for e,_ in ref):
        A=np.array([x for e,x in pose if e==el]); B=np.array([x for e,x in ref if e==el])
        if len(A)!=len(B): return np.nan
        C=np.linalg.norm(A[:,None,:]-B[None,:,:],axis=2)
        ri,ci=linear_sum_assignment(C); sq+=(C[ri,ci]**2).sum(); n+=len(ri)
    return np.sqrt(sq/n)
if __name__=='__main__':
    path,pdb,chain,lig=sys.argv[1:]
    ref=crystal_heavy(pdb,chain,lig); poses=parse_pdbqt_poses(path)
    print('poses',len(poses),'ref heavy',len(ref),'pose heavy',[len(p) for p in poses])
    print('RMSDs',[round(rmsd(p,ref),3) for p in poses])

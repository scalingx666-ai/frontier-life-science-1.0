"""Helpers to turn mmCIF coordinates into numpy arrays for interface analysis."""
import numpy as np, gemmi
from scipy.spatial import cKDTree

AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H',
     'ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W',
     'TYR':'Y','VAL':'V','MSE':'M','SEP':'S'}
VDW={'C':1.70,'N':1.55,'O':1.52,'S':1.80,'P':1.80,'SE':1.90,'F':1.47,'CL':1.75,'BR':1.85}

def atoms(st,chains=None,polymer=True,ligands=None):
    """Return dict of arrays: xyz, element, radius, chain, resnum, resname, atom, icode, aa."""
    xyz=[];ele=[];rad=[];ch=[];rn=[];res=[];an=[];aa=[]
    for chain in st[0]:
        if chains is not None and chain.name not in chains: continue
        for r in chain:
            ispoly=(r.entity_type==gemmi.EntityType.Polymer)
            if polymer and not ispoly: continue
            if (not polymer) and ligands is not None and r.name not in ligands: continue
            for a in r:
                if a.element.name=='H' or a.element.name=='D': continue
                xyz.append([a.pos.x,a.pos.y,a.pos.z]); e=a.element.name.upper(); ele.append(e)
                rad.append(VDW.get(e,1.7)); ch.append(chain.name); rn.append(r.seqid.num)
                res.append(r.name); an.append(a.name); aa.append(AA3.get(r.name,'X'))
    return dict(xyz=np.array(xyz,float),element=np.array(ele),radius=np.array(rad),
                chain=np.array(ch),resnum=np.array(rn),resname=np.array(res),
                atom=np.array(an),aa=np.array(aa))

def subset(d,sel): return {k:(v[sel] if isinstance(v,np.ndarray) and v.ndim>0 else v) for k,v in d.items()}

def chain(d,c): return subset(d,d['chain']==c)

def sasa(d,npoints=960,probe=1.4):
    """Shrake-Rupley atomic SASA; returns per-atom areas in Angstrom^2."""
    k=np.arange(npoints)+0.5
    phi=np.arccos(1-2*k/npoints); theta=np.pi*(1+np.sqrt(5))*k
    sph=np.stack([np.cos(theta)*np.sin(phi),np.sin(theta)*np.sin(phi),np.cos(phi)],1)
    R=d['radius']+probe; xyz=d['xyz']; n=len(xyz)
    tree=cKDTree(xyz); maxr=float(np.max(d['radius']))
    areas=np.zeros(n)
    for i in range(n):
        pts=xyz[i]+R[i]*sph
        nb=np.array([j for j in tree.query_ball_point(xyz[i],R[i]+probe+maxr+1e-6) if j!=i],int)
        if len(nb)==0:
            areas[i]=4*np.pi*R[i]**2; continue
        lim=probe+d['radius'][nb]
        d2=((pts[:,None,:]-xyz[nb][None,:,:])**2).sum(2)
        occ=(d2<lim[None,:]**2).any(1)
        areas[i]=4*np.pi*R[i]**2*(1-occ.mean())
    return areas

def contacts(a,b,cut=4.0):
    """Heavy-atom contact pairs between two atom sets."""
    ta=cKDTree(a['xyz']); tb=cKDTree(b['xyz'])
    pairs=ta.query_ball_tree(tb,cut)
    ia=np.repeat(np.arange(len(pairs)),[len(x) for x in pairs])
    ib=np.array([j for x in pairs for j in x],int)
    dist=np.linalg.norm(a['xyz'][ia]-b['xyz'][ib],axis=1)
    return ia,ib,dist

def rmsd(x,y):
    """Kabsch superposition of x onto y (both Nx3), returns rmsd, rotation, translation.
    Rotation/translation are for row vectors: x@R+t ~= y."""
    xc=x.mean(0); yc=y.mean(0)
    H=(x-xc).T@(y-yc); U,S,Vt=np.linalg.svd(H)
    d=np.sign(np.linalg.det(U@Vt)); D=np.diag([1,1,d]); R=U@D@Vt
    t=yc-xc@R
    return np.sqrt(((x@R+t-y)**2).sum(1).mean()),R,t

def ca_by_resnum(d,resnums):
    """C-alpha coords indexed by auth residue number, for superposition."""
    sel=np.isin(d['atom'],['CA']) & np.isin(d['resnum'],list(resnums))
    return d['resnum'][sel],d['xyz'][sel]

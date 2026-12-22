import gemmi, numpy as np, pandas as pd, math
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

# Ligand identity: RCSB CCD vs PubChem 2D record
ccd=gemmi.cif.read_file('/app/data/STI.cif').sole_block()
descriptors={gemmi.cif.as_string(r[0]):gemmi.cif.as_string(r[1]) for r in ccd.find(['_pdbx_chem_comp_descriptor.type','_pdbx_chem_comp_descriptor.descriptor'])}
ccd_inchikey=descriptors.get('InChIKey')
print('CCD InChIKey',ccd_inchikey,'formula',gemmi.cif.as_string(ccd.find_value('_chem_comp.formula')),'weight',gemmi.cif.as_string(ccd.find_value('_chem_comp.formula_weight')))
mol0=Chem.SDMolSupplier('/app/data/imatinib_5291.sdf',removeHs=False)[0]
mol=Chem.RemoveHs(mol0)
print('PubChem SDF CanonicalSMILES',Chem.MolToSmiles(mol),'InChIKey',Chem.MolToInchiKey(mol),'formula',rdMolDescriptors.CalcMolFormula(mol),'MW',Descriptors.MolWt(mol))
print('identity exact InChIKey match',ccd_inchikey==Chem.MolToInchiKey(mol))
ccdmol=Chem.MolFromSmiles(descriptors['SMILES_CANONICAL'])
print('CCD canonical SMILES canonicalized',Chem.MolToSmiles(ccdmol),'match to PubChem',Chem.MolToSmiles(ccdmol)==Chem.MolToSmiles(mol))

def atoms(chain,resnum,names=None):
 for r in chain:
  if r.seqid.num==resnum:
   return [(a.name,np.array([a.pos.x,a.pos.y,a.pos.z])) for a in r if (names is None or a.name in names) and a.element.name!='H']
 return []

def vec(chain,resnum,name):
 for r in chain:
  if r.seqid.num==resnum:
   for a in r:
    if a.name==name: return np.array([a.pos.x,a.pos.y,a.pos.z])
 raise ValueError((resnum,name))

def ring_center(chain,resnum):
 names=['CG','CD1','CD2','CE1','CE2','CZ']
 xs=[vec(chain,resnum,n) for n in names]
 return np.mean(xs,axis=0)

# Direct contacts between STI and protein, chain A of 1IEP
st=gemmi.read_structure('/app/data/1IEP.cif'); model=st[0]; chain=model['A']
lig=[r for r in chain if r.name=='STI'][0]
la=[(a.name,np.array([a.pos.x,a.pos.y,a.pos.z]),a.element.name) for a in lig if a.element.name not in ('H','D')]
pa=[]
for r in chain:
 if r.het_flag=='A':
  for a in r:
   if a.element.name not in ('H','D'): pa.append((f'{r.name}{r.seqid.num}:{a.name}',np.array([a.pos.x,a.pos.y,a.pos.z]),a.element.name))
contacts=[]
for ln,lx,le in la:
 for pn,px,pe in pa:
  dd=np.linalg.norm(lx-px)
  if dd<=4.0: contacts.append((dd,ln,le,pn,pe))
contacts.sort()
print('\nligand heavy atoms',len(la),'protein heavy atoms',len(pa),'contact pairs <=4 A',len(contacts))
print('polar N/O pairs <=3.5 A (H-bond candidates):')
for dd,ln,le,pn,pe in contacts:
 if dd<=3.5 and {le,pe}&{'N','O'}: print(f'  {ln:4s} ({le}) -- {pn:20s} ({pe}) {dd:.2f} A')
print('closest 15 heavy-atom pairs:')
for c in contacts[:15]: print(f'  {c[1]:4s} -- {c[3]:20s} {c[0]:.2f}')

# Structural superposition on an active-like reference conformation (1M52/PD173955)
def ca_dict(chain):
 return {r.seqid.num:np.array([a.pos.x,a.pos.y,a.pos.z]) for r in chain if r.het_flag=='A' for a in r if a.name=='CA'}

def kabsch(P,Q):
 pc=P.mean(0); qc=Q.mean(0)
 H=(P-pc).T@(Q-qc); U,S,Vt=np.linalg.svd(H)
 d=np.sign(np.linalg.det(Vt.T@U.T)); D=np.diag([1,1,d])
 R=Vt.T@D@U.T
 return R, qc-R@pc

def apply_transform(x,R,t): return x@R.T+t

# core excludes activation segment 381-390 and flexible termini
core=list(range(245,381))+list(range(391,490))
refst=gemmi.read_structure('/app/data/1M52.cif'); ref=refst[0]['A']
refca=ca_dict(ref)
ref_keys=[k for k in core if k in refca]
def align(chain):
 c=ca_dict(chain); keys=[k for k in ref_keys if k in c]
 P=np.array([c[k] for k in keys]); Q=np.array([refca[k] for k in keys])
 R,t=kabsch(P,Q)
 rms=np.sqrt(((apply_transform(P,R,t)-Q)**2).sum(1).mean())
 return R,t,rms
def conf_metrics(path,chain_name,ligand=None):
 s=gemmi.read_structure(path); c=s[0][chain_name]
 R,t,rms=align(c)
 pca=ca_dict(c)
 # Activation state measures
 lys=vec(c,271,'NZ'); glu=np.min([np.linalg.norm(lys-vec(c,286,o)) for o in ['OE1','OE2']])
 ring=apply_transform(ring_center(c,382),R,t)
 aspc=np.mean([apply_transform(vec(c,381,o),R,t) for o in ['OD1','OD2']],axis=0)
 ca381=apply_transform(pca[381],R,t); ca382=apply_transform(pca[382],R,t)
 # ligand contacts count
 lname=ligand
 nlig=sum(1 for r in c if r.name==lname) if lname else 0
 print(f'{path.split("/")[-1]:12s} {chain_name} {lname or "-":4s} core RMSD={rms:.2f} A; K271NZ-E286OE={glu:.2f} A; D381CA-CA382={np.linalg.norm(ca381-ca382):.2f} A; D381OD centroid={np.round(aspc,1)}, F382ring={np.round(ring,1)}; ligand copies={nlig}')
 return dict(path=path,chain=chain_name,ligand=lname,rms=rms,KE=glu,CA=np.linalg.norm(ca381-ca382),asp=aspc,ring=ring)
refR,reft,_=align(ref)
refring=apply_transform(ring_center(ref,382),refR,reft)
refasp=np.mean([apply_transform(vec(ref,381,o),refR,reft) for o in ['OD1','OD2']],axis=0)
print('\nDFG geometry after superposition onto 1M52 chain A (reference frame):')
print('reference 1M52 A Phe382 ring centroid',np.round(refring,2),'Asp381 carboxylate centroid',np.round(refasp,2))
res=[]
for path,ch,lig in [('/app/data/1IEP.cif','A','STI'),('/app/data/1IEP.cif','B','STI'),('/app/data/2HYY.cif','A','STI'),('/app/data/2HYY.cif','B','STI'),('/app/data/2HYY.cif','C','STI'),('/app/data/2HYY.cif','D','STI'),('/app/data/1M52.cif','A','P17'),('/app/data/1M52.cif','B','P17'),('/app/data/1FPU.cif','A','PRC'),('/app/data/1FPU.cif','B','PRC'),('/app/data/3CS9.cif','A','NIL'),('/app/data/2G1T.cif','A','112')]:
 try:
  z=conf_metrics(path,ch,lig)
  z['ring_displacement_from_1M52']=np.linalg.norm(z['ring']-refring)
  z['asp_displacement_from_1M52']=np.linalg.norm(z['asp']-refasp)
  print(f'  Phe382 ring displacement={z["ring_displacement_from_1M52"]:.2f} A; Asp381 carboxylate displacement={z["asp_displacement_from_1M52"]:.2f} A')
  res.append(z)
 except Exception as e: print('FAILED',path,ch,e)

def dihedral(a,b,c,d):
 b0=-(b-a); b1=c-b; b2=d-c
 b1/=np.linalg.norm(b1)
 v=b0-np.dot(b0,b1)*b1; w=b2-np.dot(b2,b1)*b1
 return np.degrees(np.arctan2(np.dot(np.cross(b1,v),w),np.dot(v,w)))
print('\nDFG torsion angles (degrees):')
for label,path,ch in [('active-like 1M52','/app/data/1M52.cif','A'),('imatinib 1IEP','/app/data/1IEP.cif','A'),('imatinib 2HYY','/app/data/2HYY.cif','A'),('nilotinib 3CS9','/app/data/3CS9.cif','A'),('src-like inactive 2G1T','/app/data/2G1T.cif','A')]:
 c=gemmi.read_structure(path)[0][ch]
 psi=dihedral(vec(c,381,'N'),vec(c,381,'CA'),vec(c,381,'C'),vec(c,382,'N'))
 phi=dihedral(vec(c,381,'C'),vec(c,382,'N'),vec(c,382,'CA'),vec(c,382,'C'))
 chi1=dihedral(vec(c,382,'N'),vec(c,382,'CA'),vec(c,382,'CB'),vec(c,382,'CG'))
 print(f'{label:22s} Asp381 psi={psi:7.1f}  Phe382 phi={phi:7.1f}  Phe382 chi1={chi1:7.1f}')

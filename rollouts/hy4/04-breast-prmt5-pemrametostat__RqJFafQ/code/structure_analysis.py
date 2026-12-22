import gemmi, numpy as np, json, pandas as pd
P='/app/data/pdb/'
def structure(p): return gemmi.read_structure(P+p+'.cif')[0]
def ca_coords(model,chain='A'):
 out={}
 for ch in model:
  if ch.name!=chain: continue
  for res in ch:
   a=res.find_atom('CA','*')
   if a and res.seqid.num: out[res.seqid.num]=np.array([a.pos.x,a.pos.y,a.pos.z])
 return out
def kabsch(X,Y):
 # row points X -> Y: Y ~ X@R + t
 xc=X.mean(0); yc=Y.mean(0)
 H=(X-xc).T@(Y-yc)
 U,S,Vt=np.linalg.svd(H)
 d=np.sign(np.linalg.det(Vt.T@U.T))
 D=np.diag([1,1,d])
 R=Vt.T@D@U.T
 t=yc-xc@R
 return R,t
ref=structure('9MGL'); refca=ca_coords(ref)
align={}
for p in ['5FA5','8VEO','7L1G','4X61']:
 c=ca_coords(structure(p)); common=sorted(set(c)&set(refca))
 X=np.array([c[i] for i in common]); Y=np.array([refca[i] for i in common])
 R,t=kabsch(X,Y); rmsd=np.sqrt(((X@R+t-Y)**2).sum(1).mean())
 align[p]=(R,t); print(p,'common CA',len(common),'alignment RMSD',rmsd)
def het_atoms(model,chain,resname,num=None,R=None,t=None):
 pts=[]; names=[]
 for ch in model:
  if ch.name!=chain: continue
  for res in ch:
   if res.name!=resname or (num is not None and res.seqid.num!=num): continue
   for a in res:
    if a.element.name=='H' or a.element.name=='D': continue
    v=np.array([a.pos.x,a.pos.y,a.pos.z])
    if R is not None: v=v@R+t
    pts.append(v); names.append(a.name)
 return np.array(pts),names
def heavy_atoms(model,chain='A',R=None,t=None):
 pts=[]
 for ch in model:
  if ch.name!=chain: continue
  for res in ch:
   if res.name in ['HOH','EDO','SO4','PEG','GOL','CL','MTA','SAM','A1BLM','3XV']: continue
   for a in res:
    if a.element.name in ['H','D']: continue
    v=np.array([a.pos.x,a.pos.y,a.pos.z]);
    if R is not None: v=v@R+t
    pts.append((res.seqid.num,res.name,a.name,v))
 return pts
lig,names=het_atoms(ref,'A','A1BLM',701)
mta,mnames=het_atoms(ref,'A','MTA',702)
print('\nA1BLM heavy atoms',len(lig),'MTA heavy atoms',len(mta),'min A1BLM-MTA distance',np.min(np.linalg.norm(lig[:,None]-mta[None,:],axis=2)))
prot=heavy_atoms(ref,'A')
contact={}
for num,rn,an,v in prot:
 dist=np.linalg.norm(lig-v,axis=1).min()
 contact.setdefault((num,rn),[]).append(dist)
rows=sorted([(num,rn,min(ds)) for (num,rn),ds in contact.items()])
print('\nResidues within 4.0 A of A1BLM:')
for num,rn,dist in rows:
 if dist<4.0: print(num,rn,round(dist,3))
act=[324,327,333,334,392,419,420,435,444]
print('\nUniProt annotated active/binding residues nearest distances:')
for num in act:
 x=[(rn,round(dist,3)) for n,rn,dist in rows if n==num]
 if x: print(num,x[0][0],x[0][1])
# transformed reference ligands/substrate
objs={}
for p,chain,res,num,label in [('5FA5','A','MTA',None,'5FA5_MTA'),('5FA5','C','ARG',3,'H4R3_arg'),('7L1G','A','SAM',None,'7L1G_SAM'),('8VEO','A','MTA',None,'8VEO_MTA'),('4X61','A','3XV',None,'4X61_EPZ015666'),('4X61','A','SAM',None,'4X61_SAM')]:
 R,t=align[p]; pts,nm=het_atoms(structure(p),chain,res,num,R,t); objs[label]=pts
 print(label,'atoms',len(pts),'centroid',pts.mean(0).round(3))
print('\nAfter protein alignment, distances to A1BLM:')
for lab,pts in objs.items():
 D=np.linalg.norm(lig[:,None]-pts[None,:],axis=2)
 print(lab,'centroid distance',round(np.linalg.norm(lig.mean(0)-pts.mean(0)),3),'min heavy atom distance',round(D.min(),3),'ligand atoms within 2.5A of reference',int((D.min(axis=1)<2.5).sum()),'/',len(lig),'reference atoms within 2.5A of ligand',int((D.min(axis=0)<2.5).sum()),'/',len(pts))
# catalytic site defined by experimental cofactor/product/substrate and reference inhibitor
refpts=np.vstack([mta]+[objs[k] for k in ['5FA5_MTA','H4R3_arg','7L1G_SAM','4X61_EPZ015666']])
D=np.linalg.norm(lig[:,None]-refpts[None,:],axis=2)
print('\nA1BLM atoms within 4 A of any reference catalytic-pocket ligand:',int((D.min(1)<4).sum()),'/',len(lig),'max nearest',round(D.min(1).max(),2))
# save
json.dump({'alignment_RMSD':{p:float(np.sqrt(((np.array([ca_coords(structure(p))[i] for i in sorted(set(ca_coords(structure(p)))&set(refca))])@align[p][0]+align[p][1]-np.array([refca[i] for i in sorted(set(ca_coords(structure(p)))&set(refca))]))**2).sum(1).mean())) for p in align},'a1blm_atoms':len(lig),'contacts_4A':[(n,rn,float(d)) for n,rn,d in rows if d<4],'min_mta_distance':float(np.min(np.linalg.norm(lig[:,None]-mta[None,:],axis=2))),'reference_distances':{lab:{'centroid':float(np.linalg.norm(lig.mean(0)-pts.mean(0))),'min':float(np.linalg.norm(lig[:,None]-pts[None,:],axis=2).min())} for lab,pts in objs.items()}},open('/app/analysis/structure_stats.json','w'),indent=2)

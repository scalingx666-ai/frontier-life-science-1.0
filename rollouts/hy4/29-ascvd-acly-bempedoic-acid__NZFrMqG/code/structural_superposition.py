import gemmi,numpy as np
def common_ca(eid1,ch1,eid2,ch2,resrange=None):
 s1=gemmi.read_structure(f'/app/data/structures/{eid1}.cif');s1.setup_entities();s2=gemmi.read_structure(f'/app/data/structures/{eid2}.cif');s2.setup_entities()
 d1={r.seqid.num:np.array([r.find_atom('CA','*').pos.x,r.find_atom('CA','*').pos.y,r.find_atom('CA','*').pos.z]) for c in s1[0] if c.name==ch1 for r in c if r.het_flag=='A' and r.find_atom('CA','*')}
 d2={r.seqid.num:np.array([r.find_atom('CA','*').pos.x,r.find_atom('CA','*').pos.y,r.find_atom('CA','*').pos.z]) for c in s2[0] if c.name==ch2 for r in c if r.het_flag=='A' and r.find_atom('CA','*')}
 keys=sorted(set(d1)&set(d2))
 if resrange: keys=[k for k in keys if resrange[0]<=k<=resrange[1]]
 return np.array([d1[k] for k in keys]),np.array([d2[k] for k in keys])
def kabsch(P,Q):
 p=P-P.mean(0);q=Q-Q.mean(0);U,S,Vt=np.linalg.svd(p.T@q);d=np.sign(np.linalg.det(Vt.T@U.T));D=np.diag([1,1,d]);Rot=Vt.T@D@U.T
 return Rot,Q.mean(0)-P.mean(0)@Rot,np.sqrt(((p@Rot-q)**2).sum()/len(p))
def ligand(eid,lig):
 s=gemmi.read_structure(f'/app/data/structures/{eid}.cif');s.setup_entities()
 return np.array([[a.pos.x,a.pos.y,a.pos.z] for c in s[0] for r in c if r.name==lig for a in r if a.element.name not in ('H','D')])
w=ligand('9R90','W1K')
for eid,ch,resrange in [('6POE','A',None),('6POE','B',None),('6POE','C',None),('6POE','D',None),('6O0H','A',None),('6O0H','B',None),('6HXH','A',None)]:
 P,Q=common_ca('9R90','A',eid,ch,resrange);R,t,rmsd=kabsch(P,Q);wt=w@R+t
 print('\nalign 9R90 A to',eid,ch,'common CA',len(P),'RMSD',round(rmsd,2))
 for lig in {'6POE':['COA'],'6O0H':['LBG','ADP'],'6HXH':['COA','ADP']}[eid]:
  x=ligand(eid,lig); cd=np.linalg.norm(wt.mean(0)-x.mean(0)); mind=np.sqrt(((wt[:,None,:]-x[None,:,:])**2).sum(2)).min()
  print(' ',lig,'centroids',round(cd,2),'min atom distance',round(mind,2),'n atoms',len(x))

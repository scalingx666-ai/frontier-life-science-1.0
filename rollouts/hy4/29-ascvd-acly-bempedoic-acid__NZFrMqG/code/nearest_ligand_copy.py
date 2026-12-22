import gemmi,numpy as np
exec(open('/app/analysis/structural_superposition.py').read().split('w=ligand')[0])
w=ligand('9R90','W1K')
def copies(eid,lig):
 s=gemmi.read_structure(f'/app/data/structures/{eid}.cif');s.setup_entities()
 return [(c.name,np.array([[a.pos.x,a.pos.y,a.pos.z] for a in r if a.element.name not in ('H','D')])) for c in s[0] for r in c if r.name==lig]
for eid,ch in [('6POE','C'),('6POE','D'),('6HXH','A'),('6O0H','B')]:
 P,Q=common_ca('9R90','A',eid,ch);R,t,rmsd=kabsch(P,Q);wt=w@R+t
 for lig in {'6POE':['COA'],'6HXH':['COA','ADP'],'6O0H':['LBG','ADP']}[eid]:
  vals=[]
  for cname,x in copies(eid,lig):
   d=np.sqrt(((wt[:,None,:]-x[None,:,:])**2).sum(2)); vals.append((d.min(),np.linalg.norm(wt.mean(0)-x.mean(0)),cname,len(x)))
  v=min(vals); print('align',eid,ch,'RMSD',round(rmsd,2),'lig',lig,'nearest copy chain',v[2],'min atom dist',round(v[0],2),'centroid dist',round(v[1],2),'atoms',v[3],'n copies',len(vals))

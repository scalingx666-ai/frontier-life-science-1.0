import gemmi, numpy as np, pandas as pd
from collections import defaultdict
def contacts(eid,lig,c=4.0):
 s=gemmi.read_structure(f'/app/data/structures/{eid}.cif'); s.setup_entities()
 out=[]
 for chain in s[0]:
  ligres=[r for r in chain if r.name==lig]
  if not ligres: continue
  prot=[]
  for ch in s[0]:
   for r in ch:
    if r.het_flag=='A': prot.append((ch.name,r))
  for lr in ligres:
   la=np.array([[a.pos.x,a.pos.y,a.pos.z] for a in lr if a.element.name not in ('H','D')])
   ln=[a.name for a in lr if a.element.name not in ('H','D')]
   for chname,r in prot:
    for a in r:
     if a.element.name in ('H','D') or a.occ<0.01: continue
     p=np.array([a.pos.x,a.pos.y,a.pos.z]); dist=np.sqrt(((la-p)**2).sum(1)); j=dist.argmin()
     if dist[j]<=c: out.append((lr.name,chain.name,chname,r.seqid.num,r.name,a.name,ln[j],float(dist[j]),a.occ,lr.seqid.num))
 return pd.DataFrame(out,columns=['lig','lig_chain','prot_chain','resnum','resname','atom','lig_atom','dist','occ','lig_seq'])
if __name__=='__main__':
 for eid,lig in [('9R90','W1K'),('9R90','ADP'),('6O0H','LBG'),('6O0H','ADP'),('6POE','COA'),('6HXH','COA'),('9T5S','A1JTY')]:
  d=contacts(eid,lig)
  print('\n===',eid,lig,'contacts',len(d),'residues',d[['prot_chain','resnum','resname']].drop_duplicates().shape[0])
  if len(d):
   g=d.groupby(['prot_chain','resnum','resname'],as_index=False).agg(min_dist=('dist','min'),n=('dist','size'))
   print(g.sort_values('min_dist').head(30).to_string(index=False))
   print('residue numbers union',sorted(set(zip(g.resnum,g.resname))))
  d.to_csv(f'/app/analysis/{eid}_{lig}_contacts.tsv',sep='\t',index=False)

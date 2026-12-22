import numpy as np
from collections import defaultdict
p='data/3RZE.pdb'
lig=[]; atoms=[]
for line in open(p):
 if line.startswith('ATOM  ') and line[21]=='A':
  res=f'{line[17:20].strip()}{int(line[22:26])}'
  coord=np.array([float(line[30:38]),float(line[38:46]),float(line[46:54])])
  atoms.append((res,coord))
 elif line.startswith('HETATM') and line[17:20]=='5EH':
  lig.append(np.array([float(line[30:38]),float(line[38:46]),float(line[46:54])]))
L=np.array(lig); P=np.array([c for _,c in atoms]); names=[n for n,_ in atoms]
d=np.linalg.norm(L[:,None,:]-P[None,:,:],axis=2); mind=d.min(0)
rd=defaultdict(lambda:np.inf)
for n,v in zip(names,mind): rd[n]=min(rd[n],v)
pocket=sorted([(int(''.join(c for c in k if c.isdigit())),k,v) for k,v in rd.items() if v<4.5])
print('ligand heavy atoms',len(L),'protein heavy atoms',len(P))
print('pocket residues <4.5 A',len(pocket))
for _,r,v in pocket: print(r,round(v,2))
print('ligand centroid',L.mean(0).round(2))

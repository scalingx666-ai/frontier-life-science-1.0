from Bio.PDB import MMCIFParser
import numpy as np
p=MMCIFParser(QUIET=True)
for pdb,lig,ion in [('5YLV','8WX','RB'),('6JXK',None,'K')]:
 s=p.get_structure(pdb,f'/app/data/raw/{pdb}.cif')[0]
 ions=[a for c in s for r in c if r.id[0]!=' ' and r.resname.strip()==ion for a in r]
 ligatoms=[a for c in s for r in c if r.id[0]!=' ' and r.resname.strip()==lig for a in r] if lig else []
 sg=s['A'][(' ',813,' ')]['SG']
 print('\n',pdb,'ion count',len(ions))
 for j,ia in enumerate(ions):
  vals={'to_Cys813_SG':np.linalg.norm(np.array(ia.get_coord())-np.array(sg.get_coord()))}
  if ligatoms: vals['min_to_lig']=min(np.linalg.norm(np.array(ia.get_coord())-np.array(a.get_coord())) for a in ligatoms)
  print(j+1,np.round(ia.get_coord(),2),{k:round(v,2) for k,v in vals.items()})

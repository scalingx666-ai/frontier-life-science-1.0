from Bio.PDB import MMCIFParser, Superimposer
import numpy as np, json
p=MMCIFParser(QUIET=True)
def get(pdb): return p.get_structure(pdb,f'/app/data/raw/{pdb}.cif')[0]
def ca(s,ch='A'):
 return {r.id[1]:r['CA'] for r in s[ch] if r.id[0]==' ' and 'CA' in r}
def het(s,name):
 return [a for c in s for r in c if r.id[0]!=' ' and r.resname.strip()==name for a in r]
def c(s,pdb,ch='A'): return np.array(s[ch][(' ',pdb,' ')].get_coord(),float)
ref=get('5YLV'); fixed=ca(ref)
out={}
for pdb,ion in [('6JXK','K'),('5YLU','RB')]:
 if pdb=='5YLU': continue
 mob=get(pdb); mobile=ca(mob)
 common=sorted(set(fixed)&set(mobile))
 sup=Superimposer(); sup.set_atoms([fixed[i] for i in common],[mobile[i] for i in common]); sup.apply(mob.get_atoms())
 print('align',pdb,'common CA',len(common),'RMSD',round(sup.rms,3))
 ions=het(mob,ion)
 lig=het(ref,'8WX'); sg=ref['A'][(' ',813,' ')]['SG']
 for k,ia in enumerate(ions):
  d_lig=min(np.linalg.norm(np.array(a.get_coord(),float)-np.array(ia.get_coord(),float)) for a in lig)
  d_sg=np.linalg.norm(np.array(ia.get_coord(),float)-np.array(sg.get_coord(),float))
  print(' ion',k+1,'coord',np.round(ia.get_coord(),2),'min distance to 8WX',round(d_lig,2),'to CYS813 SG',round(d_sg,2))
 out[pdb]={'common_CA':len(common),'rmsd':sup.rms,'ions':[{'min_dist_to_8WX':min(np.linalg.norm(np.array(a.get_coord(),float)-np.array(ia.get_coord(),float)) for a in lig),'dist_to_Cys813_SG':np.linalg.norm(np.array(ia.get_coord(),float)-np.array(sg.get_coord(),float))} for ia in ions]}
json.dump(out,open('/app/analysis/tables/structure_align.json','w'),indent=1,default=float)

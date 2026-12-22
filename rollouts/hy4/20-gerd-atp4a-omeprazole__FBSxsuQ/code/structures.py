from Bio.PDB import MMCIFParser
import numpy as np, json
parser=MMCIFParser(QUIET=True)
out={}
def coord(a): return np.array(a.get_coord(),float)
def nearest(protein,target):
 rows=[]
 for r in protein:
  d=min(np.linalg.norm(coord(a)-coord(t)) for a in r for t in target)
  rows.append((d,r))
 return sorted(rows,key=lambda x:x[0])
for pdb,lig in [('5YLU','HKT'),('5YLV','8WX'),('8IJV','PWI'),('6JXK',None)]:
 s=parser.get_structure(pdb,f'/app/data/raw/{pdb}.cif'); m=s[0]
 chains={c.id:c for c in m}
 prot=[r for r in chains['A'] if r.id[0]==' ']
 het={}
 for c in chains.values():
  for r in c:
   if r.id[0]!=' ': het.setdefault(r.resname.strip(),[]).extend(r.get_atoms())
 print('\n###',pdb,'chains',list(chains),'protein residues A',len(prot),'B',sum(r.id[0]==' ' for r in chains.get('B',[])),'het',{k:len(v) for k,v in het.items()})
 rec={'protein_A':len(prot),'het':{k:len(v) for k,v in het.items()}}
 if lig:
  la=het.get(lig,[])
  print('ligand',lig,'atoms',len(la),'centroid',np.round(np.mean([coord(a) for a in la],axis=0),2))
  near=nearest(prot,la)
  print('nearest residues',[(f'{r.resname}{r.id[1]}',round(d,2)) for d,r in near[:15]])
  cyst=[]
  for d,r in near:
   if r.resname=='CYS':
    sg=r['SG']; ds=min(np.linalg.norm(coord(sg)-coord(a)) for a in la)
    cyst.append((r.id[1],round(ds,2),round(d,2)))
  print('CYS sulfur distances',cyst[:12])
  rec['ligand']=lig; rec['nearest']=[(f'{r.resname}{r.id[1]}',round(d,2)) for d,r in near[:15]]; rec['cys_sg_distances']=cyst[:12]
 for ion in ['RB','K']:
  if ion not in het: continue
  for j,ia in enumerate(het[ion][:3]):
   near=nearest(prot,[ia]); close=[(f'{r.resname}{r.id[1]}',a.name,round(np.linalg.norm(coord(a)-coord(ia)),2)) for r in prot for a in r if np.linalg.norm(coord(a)-coord(ia))<3.5]
   close=sorted(close,key=lambda x:x[2])
   print('ion',ion,j+1,'coord',np.round(coord(ia),2),'near',close[:12])
   rec.setdefault('ions',[]).append({'ion':ion,'index':j+1,'close':close[:12]})
 out[pdb]=rec
json.dump(out,open('/app/analysis/tables/structure_summary.json','w'),indent=1)

import numpy as np,pandas as pd,glob,os,json
from rdkit import Chem,DataStructs
from rdkit.Chem import rdFingerprintGenerator
# parse PDBQT poses
def parse_poses(path):
 models=[]; cur=[]
 for l in open(path):
  if l.startswith('MODEL'): cur=[]
  elif l.startswith('ENDMDL'):
   models.append(cur); cur=[]
  elif l.startswith(('ATOM','HETATM')):
   name=l[12:16].strip(); serial=int(l[6:11]); atype=l.rstrip().split()[-1]
   coord=np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])
   cur.append((serial,atype,coord))
 if cur and not models: models=[cur]
 return models
# receptor pocket coordinates from PDB
prot=[]
for l in open('data/3RZE.pdb'):
 if l.startswith('ATOM  ') and l[21]=='A' and l[16] in ' A':
  prot.append((l[17:20].strip()+l[22:26].strip(),l[12:16].strip(),np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])))
pocket=['ASP107','TYR108','SER111','THR112','ILE115','TRP158','THR194','ASN198','PHE199','PHE424','TRP428','TYR431','PHE432','PHE435','ILE454','TYR458']
asp=np.array([c for r,n,c in prot if r=='ASP107' and n in ['OD1','OD2']])
poclist=[(r,c) for r,n,c in prot if r in pocket]
poc=np.array([c for r,c in poclist])
# reference doxepin crystal pose: prepared ligand PDBQT preserves input coordinates and atom serial numbers
ref=parse_poses('analysis/ligands/doxepin_5EH_protonated.pdbqt')[0]
cr={serial:c for serial,t,c in ref if not t.startswith('H')}
print('crystal doxepin heavy atoms',len(cr),'Asp107 O atoms',len(asp))
p=parse_poses('analysis/docking/doxepin_5EH_protonated_poses.pdbqt')[0]
heavy=[(serial,c) for serial,t,c in p if not t.startswith('H')]
common=[(serial,c) for serial,c in heavy if serial in cr]
print('docked doxepin heavy atoms',len(heavy),'serial matches to crystal',len(common))
if len(common)==len(cr):
 rms=np.sqrt(np.mean([np.sum((c-cr[serial])**2) for serial,c in common]))
 print('doxepin top-pose heavy-atom RMSD to crystal A',round(rms,2))
# score table and contacts
S=json.load(open('analysis/docking/vina_scores.json'))
rows=[]
for name,best,minbest,path in S:
 poses=parse_poses(path)
 h=np.array([c for serial,t,c in poses[0] if not t.startswith('H')])
 d_asp=np.linalg.norm(h[:,None,:]-asp[None,:,:],axis=2).min() if len(h) else np.nan
 d_poc=np.linalg.norm(h[:,None,:]-poc[None,:,:],axis=2).min(0)
 n_poc=int((d_poc<4.5).sum()); contact_res=len(set(poclist[i][0] for i in np.flatnonzero(d_poc<4.5)))
 rows.append([name,best,d_asp,n_poc,contact_res])
D=pd.DataFrame(rows,columns=['ligand','vina_kcal_mol','min_dist_to_Asp107_O_A','pocket_atoms_within_4.5A','pocket_residues_within_4.5A'])
print('\n',D.to_string(index=False,float_format=lambda x:f'{x:.3f}'))
cl=D[D.ligand.str.startswith('chlorphenamine')]
dec=D[~D.ligand.str.startswith('chlorphenamine')&~D.ligand.isin(['doxepin_5EH_protonated','diphenhydramine','pyrilamine','histamine'])]
print('\nchlorphenamine best/median',cl.vina_kcal_mol.min(),cl.vina_kcal_mol.median(),'decoy n',len(dec),'median',dec.vina_kcal_mol.median(),'best(decoy)',dec.vina_kcal_mol.min(),'percentile of chlorphenamine best',round(100*(dec.vina_kcal_mol>cl.vina_kcal_mol.min()).mean(),1))
# fingerprint similarities
gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
def mol(sdf): return Chem.SDMolSupplier(sdf,removeHs=True)[0]
base=mol('analysis/ligands/chlorphenamine_S_pubchem3d.sdf')
fp=gen.GetFingerprint(base)
print('\nTanimoto similarity to chlorphenamine (Morgan ECFP4)')
for name in ['doxepin_5EH_protonated','diphenhydramine','pyrilamine','histamine','propranolol','fluoxetine','imipramine','lidocaine','ibuprofen','caffeine','acetaminophen']:
 f=gen.GetFingerprint(mol(f'analysis/ligands/{name}.sdf'))
 print(name,round(DataStructs.TanimotoSimilarity(fp,f),3))

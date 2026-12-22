import requests,json,math,collections
from rdkit import Chem
from rdkit.Chem import AllChem
from Bio.PDB import PDBParser
from Bio.PDB.vectors import calc_angle
from scipy.spatial import cKDTree
import numpy as np

pdb='6NZP'
pdbtext=requests.get(f'https://files.rcsb.org/download/{pdb}.pdb',timeout=60).text
open('/app/data/raw/6NZP.pdb','w').write(pdbtext)
entry=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{pdb}',timeout=30).json()
chem=requests.get('https://data.rcsb.org/rest/v1/core/chemcomp/LB7',timeout=30).json()
print('resolution',entry['rcsb_entry_info']['resolution_combined'])
print('method',entry['rcsb_entry_info']['experimental_method'])
print('title',entry['struct']['title'])
print('ligand',chem['chem_comp']['id'],chem['chem_comp']['formula'],chem['rcsb_chem_comp_descriptor']['InChIKey'])
# chemical identity
pub=requests.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/134821691/property/ConnectivitySMILES,InChI,InChIKey/JSON',timeout=30).json()['PropertyTable']['Properties'][0]
nonlab=requests.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/138713709/property/ConnectivitySMILES,InChI,InChIKey/JSON',timeout=30).json()['PropertyTable']['Properties'][0]
for label,smi in [('deucravacitinib',pub['ConnectivitySMILES']),('nonlabeled',nonlab['ConnectivitySMILES']),('LB7',chem['rcsb_chem_comp_descriptor']['SMILES'])]:
 m=Chem.MolFromSmiles(smi); print(label,'canonical',Chem.MolToSmiles(m),'InChIKey',Chem.MolToInchiKey(m),'fingerprint_bits',len(Chem.AllChem.GetMorganGenerator(radius=2).GetFingerprint(m).GetOnBits()))
m1=Chem.MolFromSmiles(pub['ConnectivitySMILES']); m2=Chem.MolFromSmiles(chem['rcsb_chem_comp_descriptor']['SMILES'])
fp1=Chem.AllChem.GetMorganGenerator(radius=2).GetFingerprint(m1); fp2=Chem.AllChem.GetMorganGenerator(radius=2).GetFingerprint(m2)
from rdkit import DataStructs
print('Morgan Tanimoto deucravacitinib vs LB7',DataStructs.TanimotoSimilarity(fp1,fp2))
print('PubChem InChI',pub['InChI'],'InChIKey',pub['InChIKey'])
print('LB7 InChI',chem['rcsb_chem_comp_descriptor']['InChI'],'InChIKey',chem['rcsb_chem_comp_descriptor']['InChIKey'])
# coordinates
parser=PDBParser(QUIET=True); s=parser.get_structure('6nzp','/app/data/raw/6NZP.pdb')
lig_atoms=[]; prot_atoms=[]
for model in s:
 for chain in model:
  for res in chain:
   if res.resname=='LB7': lig_atoms += [(chain.id,res.id[1],a.name,a.element,np.array(a.coord,dtype=float)) for a in res]
   elif res.id[0]==' ': prot_atoms += [(chain.id,res.id[1],res.resname,a.name,a.element,np.array(a.coord,dtype=float)) for a in res]
 break
print('ligand instances/atoms',collections.Counter(x[1] for x in lig_atoms),len(lig_atoms),'prot atoms',len(prot_atoms))
# focus on ligand instance with chain A and its protein chain A (auth IDs in PDB format)
for chain_lig in sorted(set(x[0] for x in lig_atoms)):
 L=[x for x in lig_atoms if x[0]==chain_lig]
 P=[x for x in prot_atoms]
 tree=cKDTree(np.array([x[5] for x in P]))
 near=tree.query_ball_point(np.array([x[4] for x in L]),r=4.0)
 residues=collections.defaultdict(list)
 for li,idxs in enumerate(near):
  for pi in idxs:
   d=np.linalg.norm(L[li][4]-P[pi][5]); residues[(P[pi][0],P[pi][1],P[pi][2])].append((d,L[li][2],P[pi][3]))
 print('\nLIGAND CHAIN',chain_lig,'unique protein residues within 4 A',len(residues))
 for k,v in sorted(residues.items(),key=lambda x:(x[0][0],x[0][1])):
  print(k,'min_d',round(min(x[0] for x in v),2),'atoms',sorted(set(x[2] for x in v)))
 # H-bonds: N/O pairs <=3.5A, exclude same residue backbone N/O and require donor/acceptor labels
 hb=[]
 for la in L:
  if la[3] not in ('N','O'): continue
  for pa in P:
   if pa[4] not in ('N','O'): continue
   d=np.linalg.norm(la[4]-pa[5])
   if 2.4<d<=3.5:
    # avoid trivial adjacent backbone pairs (ligand not protein so okay)
    pair=(round(d,2),la[2],pa[0],pa[1],pa[2],pa[3])
    if pair not in hb: hb.append(pair)
 print('putative donor-acceptor pairs <=3.5A:',sorted(hb))

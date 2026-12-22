import numpy as np,requests,json
from rdkit import Chem
from rdkit.Chem import AllChem
pdb='/app/data/3E7G.pdb'
lines=open(pdb).readlines()
atoms=[x for x in lines if x.startswith('ATOM  ') and x[21]=='A']
het=[x for x in lines if x.startswith('HETATM') and x[21]=='A' and x[17:20].strip()=='AT2']
coords=np.array([[float(x[30:38]),float(x[38:46]),float(x[46:54])] for x in het])
print('chain A protein atoms',len(atoms),'AT2 atoms',len(het))
print('AT2 center',coords.mean(0),'min',coords.min(0),'max',coords.max(0))
open('/app/analysis/receptor_A.pdb','w').writelines(atoms+['TER\n','END\n'])
open('/app/analysis/AT2_A.pdb','w').writelines(het+['TER\n','END\n'])
comp=requests.get('https://data.rcsb.org/rest/v1/core/chemcomp/AT2',timeout=30).json()
smi=comp['rcsb_chem_comp_descriptor']['SMILES_stereo']
print('AT2 smiles',smi)
m=Chem.AddHs(Chem.MolFromSmiles(smi)); AllChem.EmbedMolecule(m,randomSeed=42); AllChem.MMFFOptimizeMolecule(m)
Chem.MolToMolFile(m,'/app/analysis/AT2.sdf')
json.dump({'center':coords.mean(0).tolist(),'box_size':[24,24,24],'at2_smiles':smi},open('/app/analysis/dock_box.json','w'),indent=1)

import requests,json,os,subprocess
from rdkit import Chem
from rdkit.Chem import AllChem
from vina import Vina
box=json.load(open('dock_box.json'))
refs={'S71':None,'ITU':None}
for comp in refs:
 j=requests.get(f'https://data.rcsb.org/rest/v1/core/chemcomp/{comp}',timeout=30).json()
 smi=j['rcsb_chem_comp_descriptor'].get('SMILES_stereo') or j['rcsb_chem_comp_descriptor'].get('SMILES')
 print(comp,smi)
 m=Chem.AddHs(Chem.MolFromSmiles(smi)); AllChem.EmbedMolecule(m,randomSeed=17); AllChem.MMFFOptimizeMolecule(m)
 Chem.MolToMolFile(m,comp+'.sdf')
 subprocess.run(['python','/home/agent/.local/bin/mk_prepare_ligand.py','-i',comp+'.sdf','-o',comp+'.pdbqt'],check=True,capture_output=True)
ligs=['AT2','S71','ITU','BDP','BECL']
v=Vina(sf_name='vina',seed=42)
v.set_receptor('receptor_A.pdbqt')
v.compute_vina_maps(center=box['center'],box_size=box['box_size'])
out=[]
for lig in ligs:
 v.set_ligand_from_file(lig+'.pdbqt')
 v.dock(exhaustiveness=16,n_poses=9)
 e=v.energies()
 v.write_poses(lig+'_docked.pdbqt',n_poses=9,overwrite=True)
 out.append({'ligand':lig,'best_affinity_kcal_mol':float(e[0][0]),'second_affinity':float(e[1][0]),'nposes':len(e)})
 print(lig,'best',e[0][0],'all',[round(float(x[0]),2) for x in e],flush=True)
json.dump({'box':box,'results':out},open('docking_results.json','w'),indent=1)

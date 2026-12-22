from vina import Vina
import numpy as np,os,glob,json
center=[16.89,36.07,21.99]; size=[22,22,22]
os.makedirs('analysis/docking',exist_ok=True)
results=[]
for f in sorted(glob.glob('analysis/ligands/*.pdbqt')):
 name=os.path.basename(f)[:-6]
 v=Vina(sf_name='vina',cpu=4,seed=42,verbosity=0)
 v.set_receptor('analysis/3RZE_receptor.pdbqt')
 v.set_ligand_from_file(f)
 v.compute_vina_maps(center=center,box_size=size)
 v.dock(exhaustiveness=16,n_poses=9)
 en=v.energies(n_poses=9)
 out=f'analysis/docking/{name}_poses.pdbqt'
 v.write_poses(out,n_poses=9,overwrite=True)
 results.append((name,float(en[0][0]),float(np.min(en[:,0])),out))
 print(name,'best affinity kcal/mol',round(float(en[0][0]),2),'intermolecular',round(float(en[0][1]),2),flush=True)
json.dump(results,open('analysis/docking/vina_scores.json','w'),indent=1)

import os,sys,time
from vina import Vina
v=Vina(sf_name='vina',seed=1,cpu=4)
v.set_receptor('dock/4P6G_A_rec.pdbqt')
v.set_ligand_from_file('dock/2FZ.pdbqt')
v.compute_vina_maps(center=[29.53,-19.73,17.16],box_size=[24,24,24])
t=time.time(); v.dock(exhaustiveness=8,n_poses=5); print('dock sec',time.time()-t,flush=True)
print('energies',v.energies(),flush=True)
v.write_poses('dock/test_2FZ_redock.pdbqt',n_poses=5,overwrite=True)
sys.stdout.flush(); os._exit(0)

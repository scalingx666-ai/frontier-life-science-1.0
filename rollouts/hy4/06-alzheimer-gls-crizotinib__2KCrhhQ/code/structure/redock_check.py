from vina import Vina
import numpy as np,json,time
rec='5HL1_ABD_rec.pdbqt'; ctr=(-18.286,-42.658,2.112); size=(28,24,22)
s=open('63J_crystalpose.pdbqt').read()
v=Vina(sf_name='vina',cpu=8,seed=42); v.set_receptor(rec); v.set_ligand_from_string(s); v.compute_vina_maps(center=ctr,box_size=size)
print('crystal pose Vina score (kcal/mol):',v.score(),flush=True)
# local optimization from crystal pose
v.optimize(); print('after local optimize score:',v.score(),flush=True)
t0=time.time(); v.dock(exhaustiveness=64,n_poses=9); print('exhaustiveness64 best',v.energies(n_poses=1)[0][0],'secs',time.time()-t0,flush=True)
v.write_poses('poses_redock64.pdbqt',n_poses=9)
crystal=np.load('63J_crystal_coords.npy')
def idxmap(s):
    d={}
    for l in s.splitlines():
        if l.startswith('REMARK SMILES IDX'):
            t=l.split()[3:]
            for i in range(0,len(t),2): d[int(t[i+1])]=int(t[i])
    return d
im=idxmap(s)
for model in open('poses_redock64.pdbqt').read().split('MODEL')[1:2]:
    coords={int(l[6:11]):np.array([float(l[30+8*k:38+8*k]) for k in range(3)]) for l in model.splitlines() if l.startswith(('ATOM','HETATM'))}
    pairs=[(coords[ser],crystal[ri]) for ser,ri in im.items() if ser in coords and ri<len(crystal)]
    print('RMSD top pose vs crystal',np.sqrt(np.mean([np.sum((a-b)**2) for a,b in pairs])),'pairs',len(pairs))

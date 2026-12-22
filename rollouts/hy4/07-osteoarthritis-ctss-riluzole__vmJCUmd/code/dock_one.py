import sys,os,json,time
from vina import Vina
rec,lig,seed,ex,out,center,size,cpu=sys.argv[1:]
center=[float(x) for x in center.split(',')]; size=[float(x) for x in size.split(',')]
v=Vina(sf_name='vina',seed=int(seed),cpu=int(cpu))
v.set_receptor(rec); v.set_ligand_from_file(lig)
v.compute_vina_maps(center=center,box_size=size)
v.dock(exhaustiveness=int(ex),n_poses=5)
e=v.energies(); best=float(e[0][0]); top5=[float(x[0]) for x in e[:5]]
v.write_poses(out,n_poses=5,overwrite=True)
heavy=sum(1 for line in open(lig) if line.startswith('ATOM') and (len(line)<=78 or line[77:79].strip()!='HD'))
print('RESULT '+json.dumps(dict(best=best,top5=top5,heavy=heavy,out=out)),flush=True)
sys.stdout.flush(); os._exit(0)

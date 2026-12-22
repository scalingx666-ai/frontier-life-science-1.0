from vina import Vina
import numpy as np,json,os,time,re
pockets={'catalytic_3VP0':('3VP0_A_rec.pdbqt',(19.240,-7.170,-13.550),(20,20,20)),
         'allosteric_3VOZ':('3VOZ_A_rec.pdbqt',(2.346,-9.275,-0.888),(24,20,20)),
         'allosteric_5HL1':('5HL1_ABD_rec.pdbqt',(-18.286,-42.658,2.112),(28,24,22))}
ligs=['crizotinib_conf','63J_conf','63J_crystalpose','04A_conf','B4A_conf','Q9A_conf','GLN_conf']
heavy={'crizotinib_conf':30,'63J_conf':40,'63J_crystalpose':40,'04A_conf':35,'B4A_conf':37,'Q9A_conf':24,'GLN_conf':10}
tasks=[]
for pk in pockets:
    for lg in ligs:
        if pk=='allosteric_5HL1' and lg not in ('crizotinib_conf','63J_conf','63J_crystalpose'): continue
        tasks.append((pk,lg))
def idxmap(s):
    d={}
    for l in s.splitlines():
        if l.startswith('REMARK SMILES IDX'):
            t=l.split()[3:]
            for i in range(0,len(t),2): d[int(t[i+1])]=int(t[i])
    return d
crystal=np.load('63J_crystal_coords.npy')
out=[]
for pk,lg in tasks:
    fn0=f'poses_{pk}__{lg}.pdbqt'
    if os.path.exists(fn0) and sum(1 for _ in open(fn0))>20:
        print('skip existing',pk,lg,flush=True); continue
    rec,ctr,size=pockets[pk]
    v=Vina(sf_name='vina',cpu=4,seed=42)
    v.set_receptor(rec)
    s=open(lg+'.pdbqt').read()
    v.set_ligand_from_string(s)
    t0=time.time(); v.compute_vina_maps(center=ctr,box_size=size)
    v.dock(exhaustiveness=16,n_poses=9)
    e=v.energies(n_poses=1)[0][0]
    fn=f'poses_{pk}__{lg}.pdbqt'; v.write_poses(fn,n_poses=9)
    rms=None
    if lg=='63J_crystalpose':
        im=idxmap(s)
        pose=open(fn).read().split('MODEL')[1]
        coords={int(l[6:11]):np.array([float(l[30+8*k:38+8*k]) for k in range(3)]) for l in pose.splitlines() if l.startswith(('ATOM','HETATM'))}
        pairs=[(coords[ser],crystal[ri]) for ser,ri in im.items() if ser in coords and ri<len(crystal)]
        rms=float(np.sqrt(np.mean([np.sum((a-b)**2) for a,b in pairs])))
        print('  redock pairs',len(pairs),'RMSD',rms,flush=True)
    row={'pocket':pk,'ligand':lg,'vina_kcal':float(e),'per_heavy_atom':float(e)/heavy[lg],'rms_redock':rms,'secs':round(time.time()-t0,1)}
    print(row,flush=True); out.append(row)
json.dump(out,open('dock_results.json','w'),indent=1)

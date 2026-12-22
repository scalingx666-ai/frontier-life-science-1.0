from vina import Vina
import json,os,time
pockets={'catalytic_3VP0':('3VP0_A_rec.pdbqt',(19.240,-7.170,-13.550),(20,20,20)),
         'allosteric_5HL1':('5HL1_ABD_rec.pdbqt',(-18.286,-42.658,2.112),(28,24,22))}
ligs=['ceritinib_ctrl','alectinib_ctrl','lorlatinib_ctrl','gefitinib_ctrl','erlotinib_ctrl','imatinib_ctrl']
heavy={'ceritinib_ctrl':38,'alectinib_ctrl':36,'lorlatinib_ctrl':30,'gefitinib_ctrl':31,'erlotinib_ctrl':29,'imatinib_ctrl':37}
out=[]
for pk,(rec,ctr,size) in pockets.items():
    for lg in ligs:
        fn=f'poses_ctrl_{pk}__{lg}.pdbqt'
        if os.path.exists(fn): continue
        v=Vina(sf_name='vina',cpu=4,seed=42); v.set_receptor(rec); v.set_ligand_from_file(lg+'.pdbqt')
        t0=time.time(); v.compute_vina_maps(center=ctr,box_size=size); v.dock(exhaustiveness=16,n_poses=1)
        e=float(v.energies(n_poses=1)[0][0]); v.write_poses(fn,n_poses=1)
        row={'pocket':pk,'ligand':lg,'vina_kcal':e,'per_heavy_atom':e/heavy[lg],'secs':round(time.time()-t0,1)}
        print(row,flush=True);out.append(row)
json.dump(out,open('dock_controls_results.json','w'),indent=1)

import pandas as pd,numpy as np,gemmi,itertools,os
from pose_rmsd import parse_pdbqt_poses,crystal_heavy,rmsd
D='/app/analysis/dock'
R=pd.read_csv('/app/analysis/dock_results.tsv',sep='\t')
print('rows',len(R),'errors',R.error.notna().sum() if 'error' in R else 0)
R['LigEff']=-R['best']/R['heavy']
print('\nBEST AFFINITIES BY LABEL / RECEPTOR')
S=R.groupby(['label','receptor']).agg(n=('best','size'),heavy=('heavy','first'),median_best=('best','median'),min_best=('best','min'),max_best=('best','max'),median_LigEff=('LigEff','median')).round(3)
print(S.to_string())
if R.label.str.startswith('riluzole').any():
    ril=R[(R.label=='riluzole')&(R.receptor.isin(['4P6G_A','6YYO_AAA','2R9M_A']))]
    dec=R[R.label.str.startswith('decoy-')&(R.receptor=='4P6G_A')]
    rb=ril.best.median(); print('\nRILUZOLE median best',rb,'DECoy n',len(dec),'median',dec.best.median(),'min',dec.best.min(),'max',dec.best.max())
    print('decoys scoring <= riluzole median',int((dec.best<=rb).sum()),'of',len(dec),'empirical percentile',(dec.best<=rb).mean())
    print('riluzole median LigEff',ril.LigEff.median(),'decoy median LigEff',dec.LigEff.median(),'decoys with LigEff >= riluzole',int((dec.LigEff>=ril.LigEff.median()).sum()),'of',len(dec))
    print('riluzole surface best scores',R[R.label=='riluzole_surface'].best.tolist(),'2FZ surface',R[R.label=='2FZ_surface'].best.tolist(),'2FZ catalytic',R[R.label=='2FZ_redock'].best.tolist())
# crystal ligand center refs
refs={'4P6G_A':('4P6G','A','2FZ'),'4P6G_surface':('4P6G','A','2FZ'),'6YYO_AAA':('6YYO','AAA','Q1K'),'2R9M_A':('2R9M','A','Y11')}
catatoms={}
for pdb,ch in [('4P6G','A'),('6YYO','AAA'),('2R9M','A')]:
    st=gemmi.read_structure('/app/data/pdb/'+pdb+'.cif');st.setup_entities();C=st[0][ch];a={}
    for r in C:
        if r.het_flag=='A' and r.seqid.num in [25,164,184]:
            for at in r:
                if (r.seqid.num==25 and at.name=='SG') or (r.seqid.num==164 and at.name in ['ND1','NE2']) or (r.seqid.num==184 and at.name in ['OD1','ND2']):
                    a[f'{r.name}{r.seqid.num}:{at.name}']=np.array([at.pos.x,at.pos.y,at.pos.z])
    catatoms[pdb]=a
rows=[]
for _,r in R.iterrows():
    if 'error' in R and isinstance(r.get('error'),str): continue
    poses=parse_pdbqt_poses(r.out)
    if not poses: continue
    p=poses[0]; xyz=np.array([a[1] for a in p]); ref=crystal_heavy(*refs[r.receptor])
    cen=np.array([a[1] for a in ref]).mean(0)
    cat=catatoms['4P6G' if r.receptor.startswith('4P6G') else ('6YYO' if r.receptor.startswith('6YYO') else '2R9M')]
    dcat=min(np.linalg.norm(xyz-v[None,:],axis=1).min() for v in cat.values())
    dC25=min(np.linalg.norm(xyz-cat['CYS25:SG'],axis=1))
    # symmetry-aware redocking RMSD when appropriate
    rd=np.nan; best5=np.nan; rankbest=np.nan
    if r.label.endswith('_redock'):
        rms=[rmsd(q,ref) for q in poses]; rd=rms[0]; best5=np.nanmin(rms); rankbest=int(np.nanargmin(rms))+1
    rows.append(dict(label=r.label,receptor=r.receptor,seed=r.seed,score=r.best,LigEff=r.LigEff,centroid_to_crystal_ligand=np.linalg.norm(xyz.mean(0)-cen),min_dist_to_catalytic_atoms=dcat,min_dist_to_Cys25SG=dC25,redock_RMSD=rd,best5_RMSD=best5,best5_rank=rankbest,pose_file=r.out))
C=pd.DataFrame(rows);C.to_csv('/app/analysis/dock_pose_metrics.tsv',sep='\t',index=False)
print('\nPOSE METRICS BY LABEL/RECEPTOR (median)')
cols=['centroid_to_crystal_ligand','min_dist_to_catalytic_atoms','min_dist_to_Cys25SG','redock_RMSD','best5_RMSD','best5_rank']
print(C.groupby(['label','receptor'])[cols].median().round(3).to_string())
print('\nRILUZOLE CATALYTIC POSE CONTACT SUMMARY')
for rec in ['4P6G_A','6YYO_AAA','2R9M_A','4P6G_surface']:
 q=C[(C.label=='riluzole' if rec!='4P6G_surface' else C.label=='riluzole_surface')&(C.receptor==rec)]
 if len(q): print(rec,'n',len(q),'min Cys25 distance median',round(q.min_dist_to_Cys25SG.median(),2),'range',tuple(q.min_dist_to_Cys25SG.round(2)),'fraction <6A',(q.min_dist_to_Cys25SG<6).mean(),'centroid-to-pocket median',round(q.centroid_to_crystal_ligand.median(),2))
print('\nREDOCKING CONTROLS')
for lab,rec in [('2FZ_redock','4P6G_A'),('Q1K_redock','6YYO_AAA')]:
 q=C[(C.label==lab)&(C.receptor==rec)]; print(lab,'n',len(q),'top-pose RMSDs',q.redock_RMSD.round(3).tolist(),'best-of-5 RMSDs',q.best5_RMSD.round(3).tolist(),'best ranks',q.best5_rank.tolist(),'scores',q.score.round(3).tolist(),'Cys25 min dist',q.min_dist_to_Cys25SG.round(2).tolist())
# pairwise pose reproducibility, within receptor riluzole top poses
print('\nRILUZOLE TOP-POSE REPRODUCIBILITY (element-matched RMSD, Angstrom)')
for rec in ['4P6G_A','6YYO_AAA','2R9M_A']:
 q=C[(C.label=='riluzole')&(C.receptor==rec)]
 poses=[parse_pdbqt_poses(f)[0] for f in q.pose_file]
 vals=[rmsd(a,b) for a,b in itertools.combinations(poses,2)]
 print(rec,'seeds',len(q),'pairwise median',round(np.median(vals),2),'min',round(min(vals),2),'max',round(max(vals),2))

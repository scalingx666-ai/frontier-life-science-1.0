import os,subprocess,json,concurrent.futures,csv,time
D='/app/analysis/dock'
recs={
 '4P6G_A':dict(rec=f'{D}/4P6G_A_rec.pdbqt',center=[29.527,-19.733,17.162],size=[24,24,24]),
 '6YYO_AAA':dict(rec=f'{D}/6YYO_AAA_rec.pdbqt',center=[14.524,13.194,18.452],size=[22,22,22]),
 '2R9M_A':dict(rec=f'{D}/2R9M_A_rec.pdbqt',center=[62.858,35.896,63.445],size=[22,22,22]),
 '4P6G_surface':dict(rec=f'{D}/4P6G_A_rec.pdbqt',center=[19.142,-25.100,39.749],size=[22,22,22]) }
jobs=[]
def add(label,receptor,ligand,seeds,ex=16):
    for seed in seeds:
        out=f'{D}/poses/{label}_{receptor}_s{seed}.pdbqt'
        jobs.append(dict(label=label,receptor=receptor,ligand=ligand,seed=seed,ex=ex,out=out))
os.makedirs(f'{D}/poses',exist_ok=True)
add('2FZ_redock','4P6G_A',f'{D}/2FZ.pdbqt',[1,2,3,4,5])
add('Q1K_redock','6YYO_AAA',f'{D}/Q1K.pdbqt',[1,2,3])
add('2FZ_cross_6YYO','6YYO_AAA',f'{D}/2FZ.pdbqt',[1,2,3])
add('Q1K_cross_4P6G','4P6G_A',f'{D}/Q1K.pdbqt',[1,2,3])
add('riluzole','4P6G_A',f'{D}/657.pdbqt',[1,2,3,4,5],ex=32)
add('riluzole','6YYO_AAA',f'{D}/657.pdbqt',[1,2,3,4,5],ex=32)
add('riluzole','2R9M_A',f'{D}/657.pdbqt',[1,2,3,4,5],ex=32)
add('riluzole_surface','4P6G_surface',f'{D}/657.pdbqt',[1,2,3],ex=32)
add('2FZ_surface','4P6G_surface',f'{D}/2FZ.pdbqt',[1,2,3],ex=16)
for fn in sorted(os.listdir(f'{D}/decoy_pdbqt')):
    add(fn.replace('.pdbqt',''),'4P6G_A',f'{D}/decoy_pdbqt/'+fn,[1],ex=8)
print('jobs',len(jobs),flush=True)
def run(j):
    r=recs[j['receptor']]
    log=j['out']+'.log'
    if os.path.exists(log) and os.path.exists(j['out']):
        txt=open(log).read(); lines=[x for x in txt.splitlines() if x.startswith('RESULT ')]
        if lines:
            res=json.loads(lines[0][7:]); res.pop('out',None); return dict(**j,**res)
    cmd=['python','/app/analysis/dock_one.py',r['rec'],j['ligand'],str(j['seed']),str(j['ex']),j['out'],','.join(map(str,r['center'])),','.join(map(str,r['size'])),'4']
    with open(log,'w') as lg:
        p=subprocess.run(cmd,text=True,stdout=lg,stderr=subprocess.PIPE)
    txt=open(log).read()
    if p.returncode!=0: return dict(**j,error=(p.stderr or '')[-300:]+txt[-300:])
    line=[x for x in txt.splitlines() if x.startswith('RESULT ')]
    if not line: return dict(**j,error='no result '+txt[-300:]+(p.stderr or '')[-300:])
    res=json.loads(line[0][7:]); res.pop('out',None); return dict(**j,**res)
t=time.time(); results=[]
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
    for i,r in enumerate(ex.map(run,jobs)):
        results.append(r)
        if (i+1)%10==0: print('done',i+1,'of',len(jobs),'elapsed',round(time.time()-t,1),flush=True)
with open('/app/analysis/dock_results.tsv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=sorted(set().union(*[set(r) for r in results])),delimiter='\t');w.writeheader();w.writerows(results)
print('complete',len(results),'errors',sum('error' in r for r in results),'elapsed',round(time.time()-t,1),flush=True)
for r in results:
    if 'error' in r: print('ERROR',r)

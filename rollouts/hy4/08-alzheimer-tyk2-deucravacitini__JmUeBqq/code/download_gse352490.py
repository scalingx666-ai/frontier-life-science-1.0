import os,time,requests,csv
UA={'User-Agent':'research-agent/1.0 (contact: example@example.com)'}
rows=list(csv.DictReader(open('/app/data/raw/GSE352490_filelist.txt'),delimiter='\t'))
sel=[r['Name'] for r in rows if r['Name'].endswith('cell_feature_matrix.h5') or r['Name'].endswith('cell_metadata.csv.gz')]
out='/app/data/raw/GSE352490'; os.makedirs(out,exist_ok=True)
for i,name in enumerate(sel):
    gsm=name.split('_')[0]
    url=f'https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:-3]}nnn/{gsm}/suppl/{name}'
    path=os.path.join(out,name)
    if os.path.exists(path) and os.path.getsize(path)>10000: continue
    for attempt in range(4):
        r=requests.get(url,headers=UA,timeout=60)
        if r.status_code==200 and r.content[:2]==b'\x1f\x8b' or (name.endswith('.h5') and r.content[:8]==b'\x89HDF\r\n\x1a\n'):
            open(path,'wb').write(r.content); print(i+1,'/',len(sel),name,len(r.content),flush=True); break
        print('retry',name,r.status_code,len(r.content),r.content[:50],flush=True); time.sleep(3)
    else: raise RuntimeError(url)
    time.sleep(.5)

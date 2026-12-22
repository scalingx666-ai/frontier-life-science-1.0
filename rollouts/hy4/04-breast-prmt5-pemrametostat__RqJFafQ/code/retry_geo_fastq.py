import requests,gzip,os,pandas as pd,time,random
OUT='/app/data/geo/fastq/'
E=pd.read_csv('/app/data/geo/ena_rnaseq.tsv',sep='\t')
M=pd.read_csv('/app/data/geo/gsm_metadata.tsv',sep='\t')
d={}
for _,r in E.iterrows():
 gsm='GSM'+str(r.experiment_title).split('GSM')[1].split(':')[0]
 title=M[M.gsm.eq(gsm)].title.iloc[0]
 d[r.run_accession]=dict(title=title,files=str(r.fastq_ftp).split(';'))
keep=[k for k,v in d.items() if v['title'].startswith(('Vehicle','Pemrametostat')) or '_siNG' in v['title'] or '_siPRMT5' in v['title'] or '_WT' in v['title'] or '_RBKO' in v['title']]
N=10*1024*1024
for run in sorted(keep):
 for idx,url in enumerate(d[run]['files']):
  part=OUT+f'{run}_{idx+1}.part.gz'
  if os.path.exists(part) and os.path.getsize(part)>=N-10000: continue
  for attempt in range(5):
   try:
    r=requests.get('https://'+url,headers={'Range':f'bytes=0-{N-1}'},timeout=120)
    if r.status_code in (200,206) and len(r.content)>=N-10000 and r.content[:2]==b'\x1f\x8b':
     open(part,'wb').write(r.content); print('OK',run,idx+1,len(r.content),flush=True); break
    print('bad',run,idx+1,r.status_code,len(r.content),r.text[:80],flush=True)
   except Exception as e: print('err',run,idx+1,str(e)[:100],flush=True)
   time.sleep(8+4*attempt)
  time.sleep(1)
# trim to complete paired reads
for run in sorted(keep):
 outs=[]
 for idx in [0,1]:
  lines=[]
  try:
   with gzip.open(OUT+f'{run}_{idx+1}.part.gz','rt') as h:
    for line in h: lines.append(line)
  except (EOFError,OSError): pass
  outs.append(lines[:(len(lines)//4)*4])
 n=min(len(outs[0]),len(outs[1]))//4
 for idx,lines in enumerate(outs):
  if n: 
   with gzip.open(OUT+f'{run}_{idx+1}.fastq.gz','wt') as h:h.writelines(lines[:4*n])
 print(run,d[run]['title'],n,flush=True)

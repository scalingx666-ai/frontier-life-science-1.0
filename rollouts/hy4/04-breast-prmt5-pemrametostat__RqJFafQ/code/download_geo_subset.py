import requests,gzip,os,concurrent.futures,csv,sys
OUT='/app/data/geo/fastq/'; os.makedirs(OUT,exist_ok=True)
d={}
for line in open('/app/data/geo/ena_rnaseq.tsv'):
 pass
import pandas as pd
E=pd.read_csv('/app/data/geo/ena_rnaseq.tsv',sep='\t')
M=pd.read_csv('/app/data/geo/gsm_metadata.tsv',sep='\t')
S=pd.read_csv('/app/data/geo/sra_samples.tsv',sep='\t')
# map run to GSM title via experiment title
for _,r in E.iterrows():
 run=r.run_accession; files=str(r.fastq_ftp).split(';')
 gsm=str(r.experiment_title).split('GSM')[1].split(':')[0] if 'GSM' in str(r.experiment_title) else ''
 d[run]=dict(title=M[M.gsm.eq('GSM'+gsm)].title.iloc[0] if len(M[M.gsm.eq('GSM'+gsm)]) else '',gsm='GSM'+gsm,files=files)
# choose runs from series of interest
keep=[]
for run,v in d.items():
 if v['title'].startswith(('Vehicle','Pemrametostat')) or '_siNG' in v['title'] or '_siPRMT5' in v['title'] or '_WT' in v['title'] or '_RBKO' in v['title']:
  keep.append(run)
keep=sorted(keep); print('samples',len(keep))
bytes_range=20*1024*1024
def fetch(run,idx,url):
 path=OUT+f'{run}_{idx+1}.part.gz'
 if os.path.exists(path) and os.path.getsize(path)>=bytes_range-1: return path
 r=requests.get('https://'+url,headers={'Range':f'bytes=0-{bytes_range-1}'},timeout=180)
 open(path,'wb').write(r.content)
 return path
with concurrent.futures.ThreadPoolExecutor(4) as ex:
 futures=[]
 for run in keep:
  for idx,url in enumerate(d[run]['files']): futures.append(ex.submit(fetch,run,idx,url))
 for f in concurrent.futures.as_completed(futures):
  try: f.result()
  except Exception as e: print('download error',e)
# trim both mates to equal complete read records
for run in keep:
 outs=[]
 for idx in [0,1]:
  part=OUT+f'{run}_{idx+1}.part.gz'; lines=[]
  try:
   with gzip.open(part,'rt') as h:
    for line in h: lines.append(line)
  except (EOFError,OSError): pass
  lines=lines[:(len(lines)//4)*4]
  outs.append(lines)
 n=min(len(outs[0]),len(outs[1]))//4
 for idx,lines in enumerate(outs):
  with gzip.open(OUT+f'{run}_{idx+1}.fastq.gz','wt') as h: h.writelines(lines[:4*n])
 print(run,d[run]['title'],'paired reads',n,flush=True)

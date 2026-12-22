import os,sys,subprocess,time,random,concurrent.futures
from pathlib import Path
FILES=[
('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE197nnn/GSE197289/suppl/GSE197289_snRNA-seq_human_raw_counts.RDS.gz','data/large/GSE197289_human_raw_counts.RDS.gz',182486123),
('https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6276nnn/GSM6276892/suppl/GSM6276892_male_1_normalized_expression_matrix.csv.gz','data/large/GSM6276892_male_1_normalized_expression_matrix.csv.gz',140475011),
('https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6276nnn/GSM6276895/suppl/GSM6276895_female_2_normalized_expression_matrix.csv.gz','data/large/GSM6276895_female_2_normalized_expression_matrix.csv.gz',125234859),
('https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6276nnn/GSM6276896/suppl/GSM6276896_10X_ec_ct_normalized_expression_matrix.csv.gz','data/large/GSM6276896_10X_ec_ct_normalized_expression_matrix.csv.gz',164422508),
('https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6276nnn/GSM6276897/suppl/GSM6276897_10X_ec_ar_normalized_expression_matrix.csv.gz','data/large/GSM6276897_10X_ec_ar_normalized_expression_matrix.csv.gz',152244146),
]

def part(job):
 url,path,start,end=job
 expected=end-start+1
 dest=f'{path}.part{start:09d}'
 if os.path.exists(dest) and os.path.getsize(dest)==expected: return dest
 for attempt in range(12):
  u=url+f'?r={start}-{random.randint(0,10**9)}'
  try:
   subprocess.run(['curl','-sSL','-f','-A','Mozilla/5.0','--max-time','180','--connect-timeout','20','-H',f'Range: bytes={start}-{end}',u,'-o',dest+'.tmp'],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
   n=os.path.getsize(dest+'.tmp')
   if n==expected:
    os.replace(dest+'.tmp',dest); return dest
   print('SHORT',path,start,n,expected,flush=True)
  except Exception as e: print('ERR',path,start,attempt,type(e).__name__,flush=True)
  time.sleep(min(2*(attempt+1),10))
 raise RuntimeError(f'failed {path} {start}-{end}')

def fetch(url,path,size,seg=8000000):
 if os.path.exists(path) and os.path.getsize(path)==size:
  print('ALREADY',path,flush=True); return
 jobs=[(url,path,s,min(size-1,s+seg-1)) for s in range(0,size,seg)]
 print('START',path,'segments',len(jobs),flush=True); t=time.time()
 with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
  parts=list(ex.map(part,jobs))
 parts.sort(key=lambda x:int(x.rsplit('part',1)[1]))
 with open(path,'wb') as out:
  for p in parts:
   out.write(open(p,'rb').read())
 for p in parts: os.remove(p)
 print('DONE',path,'bytes',os.path.getsize(path),'sec',round(time.time()-t,1),flush=True)

if __name__=='__main__':
 idx=[int(x) for x in sys.argv[1:]] or list(range(len(FILES)))
 for i in idx: fetch(*FILES[i])

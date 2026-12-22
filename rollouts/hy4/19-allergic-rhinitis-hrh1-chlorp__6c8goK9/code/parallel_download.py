import os, sys, requests, concurrent.futures, time
from pathlib import Path
URLS = [
('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE197nnn/GSE197289/suppl/GSE197289_snRNA-seq_human_raw_counts.RDS.gz','data/large/GSE197289_human_raw_counts.RDS.gz',182486123),
('https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6276nnn/GSM6276892/suppl/GSM6276892_male_1_normalized_expression_matrix.csv.gz','data/large/GSM6276892_male_1_normalized_expression_matrix.csv.gz',140475011),
('https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6276nnn/GSM6276895/suppl/GSM6276895_female_2_normalized_expression_matrix.csv.gz','data/large/GSM6276895_female_2_normalized_expression_matrix.csv.gz',125234859),
('https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6276nnn/GSM6276896/suppl/GSM6276896_10X_ec_ct_normalized_expression_matrix.csv.gz','data/large/GSM6276896_10X_ec_ct_normalized_expression_matrix.csv.gz',164422508),
('https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6276nnn/GSM6276897/suppl/GSM6276897_10X_ec_ar_normalized_expression_matrix.csv.gz','data/large/GSM6276897_10X_ec_ar_normalized_expression_matrix.csv.gz',152244146),
]

def fetch(args):
    url,path,start,end=args
    dest=f'{path}.part{start:09d}'
    if os.path.exists(dest) and os.path.getsize(dest)==end-start+1: return (dest,end-start+1)
    for attempt in range(6):
        try:
            r=requests.get(url,headers={'Range':f'bytes={start}-{end}'},timeout=(20,300))
            if r.status_code not in (200,206): raise RuntimeError(f'HTTP {r.status_code}')
            data=r.content
            if len(data)!=end-start+1: raise RuntimeError(f'short {len(data)} expected {end-start+1}')
            open(dest,'wb').write(data)
            return (dest,len(data))
        except Exception as e:
            print('retry',attempt,path,start,e,flush=True); time.sleep(2*(attempt+1))
    raise RuntimeError(f'failed {path} {start}-{end}')

def one(url,path,size,nparts=16):
    step=(size+nparts-1)//nparts
    jobs=[(url,path,s,min(size-1,s+step-1)) for s in range(0,size,step)]
    print('START',path,'size',size,'segments',len(jobs),flush=True)
    t=time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
        results=list(ex.map(fetch,jobs))
    parts=sorted([p for p,_ in results],key=lambda x:int(x.rsplit('part',1)[1]))
    with open(path,'wb') as out:
        for p in parts:
            out.write(open(p,'rb').read()); os.remove(p)
    print('DONE',path,'size',os.path.getsize(path),'seconds',round(time.time()-t,1),flush=True)

if __name__=='__main__':
    items=URLS
    if len(sys.argv)>1: items=[URLS[int(x)] for x in sys.argv[1:]]
    for item in items: one(*item)

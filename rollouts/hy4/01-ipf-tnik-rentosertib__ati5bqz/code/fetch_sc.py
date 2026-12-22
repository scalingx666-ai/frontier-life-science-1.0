import os, requests, concurrent.futures, time, hashlib
url='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE135nnn/GSE135893/suppl/GSE135893_matrix.mtx.gz'
size=1076137992; chunk=30_000_000
outdir='/app/data/sc_chunks'; os.makedirs(outdir,exist_ok=True)
ranges=[(i,min(i+chunk-1,size-1)) for i in range(0,size,chunk)]
s=requests.Session(); s.headers.update({'User-Agent':'Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 Chrome/120 Safari/537.36'})
def get(r):
    a,b=r; f=f'{outdir}/{a:010d}'
    if os.path.exists(f) and os.path.getsize(f)==b-a+1: return (a,'cached')
    for k in range(6):
        try:
            resp=s.get(url,headers={'Range':f'bytes={a}-{b}'},timeout=180)
            if resp.status_code==206 and len(resp.content)==b-a+1:
                open(f,'wb').write(resp.content); return (a,'ok')
        except Exception as e: pass
        time.sleep(1+k)
    return (a,'FAIL')
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
    results=list(ex.map(get,ranges))
print('chunks',len(results),'ok',sum(1 for _,x in results if x in ('ok','cached')),'fail',[r for r in results if r[1]=='FAIL'])
if not any(x=='FAIL' for _,x in results):
    with open('/app/data/GSE135893_matrix.mtx.gz','wb') as o:
        for a,b in ranges: o.write(open(f'{outdir}/{a:010d}','rb').read())
    print('total',os.path.getsize('/app/data/GSE135893_matrix.mtx.gz'))

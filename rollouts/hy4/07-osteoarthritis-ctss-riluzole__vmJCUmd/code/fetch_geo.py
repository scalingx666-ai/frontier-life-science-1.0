import os, requests, time
BASE='https://ftp.ncbi.nlm.nih.gov/geo/series/'
FILES=[
 ('GSE104nnn/GSE104782/suppl/','GSE104782_allcells_UMI_count.txt.gz'),
 ('GSE104nnn/GSE104782/suppl/','GSE104782_Table_Cell_quality_information_and_clustering_information.xlsx'),
 ('GSE255nnn/GSE255460/suppl/','GSE255460_metadata.csv.gz'),
 ('GSE255nnn/GSE255460/suppl/','GSE255460_sc_counts.txt.tar.gz'),
 ('GSE324nnn/GSE324993/suppl/','GSE324993_cell_annotation.txt.gz'),
 ('GSE324nnn/GSE324993/suppl/','GSE324993_sample_metadata.txt.gz'),
]
s=requests.Session()
for sub,fn in FILES:
    url=BASE+sub+fn; path='/app/data/'+fn
    h=s.head(url,allow_redirects=True,timeout=30); expected=int(h.headers['Content-Length'])
    cur=os.path.getsize(path) if os.path.exists(path) else 0
    print(fn,'expected',expected,'existing',cur,flush=True)
    if cur==expected: continue
    for attempt in range(15):
        cur=os.path.getsize(path) if os.path.exists(path) else 0
        if cur==expected: break
        try:
            hdr={'Range':f'bytes={cur}-'} if cur else {}
            r=s.get(url,headers=hdr,stream=True,timeout=(30,300)); print(' status',r.status_code,'range',r.headers.get('Content-Range'),flush=True)
            if cur and r.status_code!=206: raise IOError('range unsupported')
            if not cur and r.status_code not in (200,206): raise IOError('bad status')
            mode='ab' if cur and r.status_code==206 else 'wb'
            with open(path,mode) as f:
                for chunk in r.iter_content(4<<20): f.write(chunk)
        except Exception as e: print(' retry',attempt,repr(e),flush=True); time.sleep(2)
        print('  size',os.path.getsize(path),flush=True)
    assert os.path.getsize(path)==expected,(fn,os.path.getsize(path),expected)

import requests, os, subprocess, sys, time, h5py, csv
rows=[r for r in csv.DictReader(open('/app/data/ftp/GSE129308_filelist.txt'),delimiter='\t') if r['Type']=='H5']
want=[r['Name'] for r in rows if any(k in r['Name'] for k in ['_1-MAP2_','_1-AT8_','_2-MAP2_','_2-AT8_','_3-MAP2_','_3-AT8_','_4-MAP2_','_4-AT8_','Control-1-MAP2_','Control-2-MAP2_','Control-3-MAP2_','Control-4-MAP2_'])]
size={r['Name']:int(r['Size']) for r in rows}
UA='Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 Chrome/120 Safari/537.36'
for name in want:
    gsm=name.split('_')[0]
    stem='GSM'+gsm[3:-3]+'nnn'
    url=f'https://ftp.ncbi.nlm.nih.gov/geo/samples/{stem}/{gsm}/suppl/{name}'
    out=name.replace('_filtered_feature_bc_matrix.h5','.h5')
    exp=size[name]; ok=False
    for i in range(40):
        cur=os.path.getsize(out) if os.path.exists(out) else 0
        if cur==exp:
            try: h5py.File(out,'r').close(); ok=True; print('OK',out,exp,'cached'); break
            except: os.remove(out); cur=0
        try:
            r=requests.get(url,headers={'User-Agent':UA,'Range':f'bytes={cur}-'} if cur else {'User-Agent':UA},timeout=30)
            b=r.content
            if len(b)>1000 and b'Blocked Diagnostic' not in b[:4000]:
                if r.status_code==206 and cur: mode='ab'
                elif r.status_code==200 and cur: mode='wb'; cur=0
                else: mode='ab' if cur else 'wb'
                with open(out,mode) as fh: fh.write(b)
        except Exception as e: print('err',out,i,str(e)[:80])
        now=os.path.getsize(out) if os.path.exists(out) else 0
        if now==exp:
            try: h5py.File(out,'r').close(); ok=True; print('OK',out,exp,'attempt',i,flush=True); break
            except Exception as e: print('h5 bad',out,e,flush=True); os.remove(out)
        else: print('partial',out,now,'/',exp,'attempt',i,flush=True)
        time.sleep(1.5)
    if not ok: print('FAIL',out,flush=True)

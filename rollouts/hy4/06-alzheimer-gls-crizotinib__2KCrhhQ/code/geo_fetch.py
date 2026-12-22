import requests,time,sys,os
def fetch(path,out,tries=20,check=None):
    url=path if path.startswith('http') else 'https://ftp.ncbi.nlm.nih.gov/geo/'+path
    for k in range(tries):
        try:
            r=requests.get(url,timeout=90,headers={'User-Agent':'Mozilla/5.0 (research analysis)'})
            b=r.content
            ok=(r.status_code==200 and (b'Access Denied' not in b[:4000] and b'misuse' not in b[:4000] and b'WWW Error Blocked' not in b[:4000]))
            if check: ok=ok and check(b)
            if ok:
                open(out,'wb').write(b); print('OK',url,len(b),'try',k+1,flush=True); return True
        except Exception as e: pass
        time.sleep(3)
    print('FAIL',url,flush=True); return False
if __name__=='__main__': fetch(sys.argv[1],sys.argv[2])

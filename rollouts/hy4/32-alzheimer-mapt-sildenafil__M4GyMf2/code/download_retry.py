import requests, time, sys, os, random
UAS=["Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/120.0.0.0 Safari/537.36",
     "Mozilla/5.0 (Windows NT 10.0; Win64; x64; rv:121.0) Gecko/20100101 Firefox/121.0",
     "curl/8.5.0"]
def get(url,out,tries=12):
    if os.path.exists(out) and os.path.getsize(out)>5000 and b'Blocked Diagnostic' not in open(out,'rb').read(2000):
        print('exists',out,os.path.getsize(out)); return True
    for i in range(tries):
        try:
            r=requests.get(url,headers={'User-Agent':random.choice(UAS)},timeout=90)
            b=r.content
            if r.status_code==200 and len(b)>1000 and b'Blocked Diagnostic' not in b[:4000] and b'302 Found' not in b[:200]:
                open(out,'wb').write(b); print('OK',out,len(b),'try',i); return True
            print('retry',out,i,r.status_code,len(b))
        except Exception as e: print('err',out,i,e)
        time.sleep(3+2*i)
    return False
if __name__=='__main__':
    for pair in sys.argv[1:]:
        url,out=pair.split('|')
        get(url,out)

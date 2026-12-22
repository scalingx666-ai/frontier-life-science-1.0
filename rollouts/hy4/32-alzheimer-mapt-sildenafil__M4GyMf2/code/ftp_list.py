import requests, sys, time, re
UA={'User-Agent':'Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 Chrome/120 Safari/537.36'}
for acc in sys.argv[1:]:
    n=acc.replace('GSE','')
    pre='GSE'+n[:max(3,len(n)-3)].ljust(len(n)-3,'n') if len(n)>3 else 'GSE'+n+'nnn'
    # NCBI convention: GSE254nnn for GSE254742
    stem = 'GSE'+n[:-3]+'nnn' if len(n)>3 else 'GSE'+n+'nnn'
    url=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{stem}/{acc}/'
    try:
        r=requests.get(url,headers=UA,timeout=40)
        print('==',acc,url,r.status_code,len(r.content))
        for sub in ('suppl/','matrix/','miniml/','soft/'):
            rr=requests.get(url+sub,headers=UA,timeout=40)
            if rr.status_code==200 and 'Index of' in rr.text[:300]:
                names=re.findall(r'<a href="([^"?/][^"?]*)">([^<]*)</a>\s*(\S*)',rr.text)
                print(' ',sub,[(a,c) for a,b,c in names])
            else: print(' ',sub,rr.status_code,len(rr.content),rr.text[:80].replace('\n',' '))
            time.sleep(0.4)
    except Exception as e: print(acc,'ERR',e)

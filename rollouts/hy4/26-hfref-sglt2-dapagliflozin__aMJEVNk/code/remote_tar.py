import requests, math, sys, re
URL='https://storage.googleapis.com/adult-gtex/bulk-qtl/v8/single-tissue-cis-qtl/GTEx_Analysis_v8_eQTL.tar'
s=requests.Session()
r=s.get(URL,headers={'Range':'bytes=0-0'},timeout=60)
total=int(r.headers['Content-Range'].split('/')[-1]);print('total',total,flush=True)
def get(a,b):
 rr=s.get(URL,headers={'Range':f'bytes={a}-{b}'},timeout=120);rr.raise_for_status();return rr.content
off=0; entries=[]
while off<total:
 hdr=get(off,off+511)
 if hdr==b'\0'*512:break
 name=hdr[0:100].split(b'\0')[0].decode()
 size=int(hdr[124:136].split(b'\0')[0].decode().strip() or '0',8)
 typ=hdr[156:157]
 dataoff=off+512; blocks=math.ceil(size/512)
 entries.append((name,size,typ.decode(),dataoff))
 off=dataoff+blocks*512
print('members',len(entries),flush=True)
for e in entries[:20]:print(e,flush=True)
print('kidney/heart:',[e for e in entries if any(k in e[0] for k in ('Kidney_Cortex','Heart_Left','Small_Intestine'))],flush=True)

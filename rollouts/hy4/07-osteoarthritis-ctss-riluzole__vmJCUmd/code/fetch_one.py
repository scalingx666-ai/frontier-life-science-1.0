import os,requests,sys,time
url,path=sys.argv[1],sys.argv[2]
s=requests.Session(); exp=int(s.head(url,timeout=30).headers['Content-Length'])
print('expected',exp,flush=True)
for i in range(10):
 cur=os.path.getsize(path) if os.path.exists(path) else 0
 if cur==exp: break
 try:
  hdr={'Range':f'bytes={cur}-'} if cur else {}
  r=s.get(url,headers=hdr,stream=True,timeout=(30,600))
  assert r.status_code==(206 if cur else 200),(r.status_code,r.text[:100])
  with open(path,'ab' if cur else 'wb') as f:
   for chunk in r.iter_content(8<<20): f.write(chunk)
  print('chunk',cur,'->',os.path.getsize(path),flush=True)
 except Exception as e: print('retry',i,repr(e),flush=True); time.sleep(3)
assert os.path.getsize(path)==exp
print('complete',os.path.getsize(path),repr(open(path,'rb').read(8)),flush=True)

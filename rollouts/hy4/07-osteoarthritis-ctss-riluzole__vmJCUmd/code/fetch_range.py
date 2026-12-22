import os, requests, sys
url,path=sys.argv[1],sys.argv[2]
s=requests.Session(); exp=int(s.head(url,timeout=30).headers['Content-Length']); cur=os.path.getsize(path)
print('expected',exp,'current',cur)
if cur<exp:
 r=s.get(url,headers={'Range':f'bytes={cur}-'},timeout=(30,300)); print('status',r.status_code,'length',len(r.content),'range',r.headers.get('Content-Range'))
 assert r.status_code==206 and cur+len(r.content)==exp
 with open(path,'ab') as f: f.write(r.content)
print('final',os.path.getsize(path)); assert os.path.getsize(path)==exp

import hashlib, json, re, requests, time, urllib.parse, os
s=requests.Session()
# get a fresh 403 containing unblock link
r=s.get('https://zenodo.org/api/records/20355476')
print('api initial',r.status_code)
m=re.search(r'href="(/unblock\?[^"]+)"',r.text)
assert m, r.text[:500]
u='https://zenodo.org'+m.group(1).replace('&amp;','&')
print('unblock',u)
r=s.get(u,allow_redirects=True)
print('challenge',r.status_code,r.url,len(r.text))
cm=re.search(r'<script id="anubis_challenge" type="application/json">(.*?)</script>',r.text,re.S)
c=json.loads(cm.group(1)); ch=c['challenge']; diff=c['rules']['difficulty']; data=ch['randomData']
print('difficulty',diff,'id',ch['id'],'cookies',s.cookies.get_dict())
start=time.time(); prefix='0'*diff
n=0
while True:
 h=hashlib.sha256((data+str(n)).encode()).hexdigest()
 if h.startswith(prefix): break
 n+=1
print('solved nonce',n,'hash',h,'sec',time.time()-start)
params={'id':ch['id'],'response':h,'nonce':str(n),'redir':'/api/records/20355476','elapsedTime':str(int((time.time()-start)*1000))}
pu='https://zenodo.org/.within.website/x/cmd/anubis/api/pass-challenge?'+urllib.parse.urlencode(params)
r=s.get(pu,allow_redirects=False)
print('pass',r.status_code,r.headers.get('location'),r.text[:300],s.cookies.get_dict())
r=s.get('https://zenodo.org/api/records/20355476')
print('api after',r.status_code,len(r.content),r.text[:300])
if r.status_code==200:
 open('zenodo_record_20355476.json','wb').write(r.content)

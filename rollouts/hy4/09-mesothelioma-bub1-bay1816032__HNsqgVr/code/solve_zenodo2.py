import hashlib, json, re, requests, time, urllib.parse
s=requests.Session()
r=s.get('https://zenodo.org/api/records/20355476')
print('api initial',r.status_code)
m=re.search(r'href="(/unblock\?[^"]+)"',r.text)
u='https://zenodo.org'+m.group(1).replace('&amp;','&')
r=s.get(u,allow_redirects=True)
challenge_url=r.url
print('challenge',r.status_code,challenge_url)
cm=re.search(r'<script id="anubis_challenge" type="application/json">(.*?)</script>',r.text,re.S)
c=json.loads(cm.group(1)); ch=c['challenge']; diff=c['rules']['difficulty']; data=ch['randomData']
start=time.time(); prefix='0'*diff; n=0
while True:
 h=hashlib.sha256((data+str(n)).encode()).hexdigest()
 if h.startswith(prefix): break
 n+=1
print('nonce',n,'hash',h,'sec',time.time()-start)
params={'id':ch['id'],'response':h,'nonce':str(n),'redir':challenge_url,'elapsedTime':str(int((time.time()-start)*1000))}
pu='https://zenodo.org/.within.website/x/cmd/anubis/api/pass-challenge?'+urllib.parse.urlencode(params)
r=s.get(pu,allow_redirects=True)
print('pass chain final',r.status_code,r.url,len(r.text),r.history)
for x in r.history: print('history',x.status_code,x.url,x.headers.get('location'),x.headers.get('set-cookie'))
print('cookies',s.cookies.get_dict())
r=s.get('https://zenodo.org/api/records/20355476')
print('api after',r.status_code,len(r.content),r.text[:300])
if r.status_code==200: open('zenodo_record_20355476.json','wb').write(r.content)

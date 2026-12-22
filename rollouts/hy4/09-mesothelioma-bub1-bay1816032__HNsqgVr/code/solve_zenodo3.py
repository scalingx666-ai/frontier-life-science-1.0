import hashlib, json, re, requests, time, urllib.parse
s=requests.Session()
r=s.get('https://zenodo.org/api/records/20355476'); u='https://zenodo.org'+re.search(r'href="(/unblock\?[^"]+)"',r.text).group(1).replace('&amp;','&')
r=s.get(u,allow_redirects=True); challenge_url=r.url
c=json.loads(re.search(r'<script id="anubis_challenge" type="application/json">(.*?)</script>',r.text,re.S).group(1)); ch=c['challenge']; diff=c['rules']['difficulty']; data=ch['randomData']
n=0; prefix='0'*diff; start=time.time()
while True:
 h=hashlib.sha256((data+str(n)).encode()).hexdigest()
 if h.startswith(prefix): break
 n+=1
params={'id':ch['id'],'response':h,'nonce':str(n),'redir':challenge_url,'elapsedTime':str(int((time.time()-start)*1000))}
pu='https://zenodo.org/.within.website/x/cmd/anubis/api/pass-challenge?'+urllib.parse.urlencode(params)
r=s.get(pu,allow_redirects=True)
open('zenodo_unblock_final.html','w').write(r.text)
print('final url',r.url,'status',r.status_code,'cookies',s.cookies.get_dict())
print(r.text[0:5000])
t=re.search(r'name="t" value="([^"]+)"',r.text).group(1); ref=re.search(r'name="ref" value="([^"]+)"',r.text).group(1)
r2=s.post('https://zenodo.org/unblock',data={'t':t,'ref':ref,'website':''},allow_redirects=True)
print('POST',r2.status_code,r2.url,len(r2.text),r2.text[:1000]); print('cookies',s.cookies.get_dict())
r3=s.get('https://zenodo.org/api/records/20355476'); print('API',r3.status_code,len(r3.content),r3.text[:300])
if r3.status_code==200: open('zenodo_record_20355476.json','wb').write(r3.content)

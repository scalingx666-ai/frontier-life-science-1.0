import requests,re,html,base64,sys
q=sys.argv[1]
url='https://www.bing.com/search'
r=requests.get(url,params={'q':q,'setlang':'en-US','cc':'us','count':30},headers={'User-Agent':'Mozilla/5.0'},timeout=30)
text=r.text
blocks=re.findall(r'<li class="b_algo".*?</li>',text,re.S)
for b in blocks:
 m=re.search(r'<h2><a[^>]*href="([^"]+)"[^>]*>(.*?)</a>',b,re.S)
 if not m:continue
 link=html.unescape(m.group(1))
 u=re.search(r'[?&]u=a1([^&]+)',link)
 if u:
  try: link=base64.urlsafe_b64decode(u.group(1)+'===').decode()
  except: pass
 title=html.unescape(re.sub('<[^>]+>','',m.group(2)))
 cap=re.search(r'<p class="b_lineclamp2"[^>]*>(.*?)</p>',b,re.S)
 desc=html.unescape(re.sub('<[^>]+>','',cap.group(1))) if cap else ''
 print(link,'\n ',title,'\n ',desc[:300])

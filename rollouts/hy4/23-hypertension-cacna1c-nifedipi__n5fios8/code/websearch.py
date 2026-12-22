#!/usr/bin/env python3
import requests,re,html,sys
from urllib.parse import urlparse
q=' '.join(sys.argv[1:]) or 'nifedipine Cav1.2 patch clamp voltage dependent inhibition raw data'
s=requests.get('https://www.bing.com/search',params={'q':q,'count':30},headers={'User-Agent':'Mozilla/5.0'},timeout=30).text
items=re.findall(r'<li class="b_algo".*?</li>',s,re.S)
print('items',len(items))
for it in items:
 m=re.search(r'<h2[^>]*>\s*<a[^>]*href="([^"]+)"[^>]*>(.*?)</a>',it,re.S)
 if not m: continue
 u=html.unescape(m.group(1)); t=html.unescape(re.sub('<[^>]+>','',m.group(2)))
 sn=re.search(r'<p[^>]*>(.*?)</p>',it,re.S)
 sn=html.unescape(re.sub('<[^>]+>','',sn.group(1))) if sn else ''
 print('-',t[:180],'\n ',u[:250],'\n ',sn[:250])

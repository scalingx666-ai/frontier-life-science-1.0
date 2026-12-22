import json,requests,os
from concurrent.futures import ThreadPoolExecutor,as_completed
files=[]
for fn in ['lincs_beclometasone_sigs.json','lincs_beclomethasone_dipropionate_sigs.json']:
 for x in json.load(open(fn)):
  m=x['meta']; u=m.get('persistent_id')
  if u and u.endswith('.tsv') and m.get('filename','').endswith('.tsv'): files.append((m['filename'],u))
print('n files',len(files))
def get(item):
 fn,u=item; path='/app/data/lincs_sigs/'+fn
 if os.path.exists(path) and os.path.getsize(path)>10000: return fn,'exists',os.path.getsize(path)
 r=requests.get(u,timeout=60)
 if r.status_code==200 and r.text.startswith('symbol\tCD-coefficient'):
  open(path,'w').write(r.text); return fn,'ok',len(r.content)
 return fn,'bad',(r.status_code,len(r.content),r.text[:50])
with ThreadPoolExecutor(max_workers=12) as ex:
 futs=[ex.submit(get,x) for x in files]
 for i,f in enumerate(as_completed(futs)):
  res=f.result()
  if res[1]!='ok' or i%30==0: print(res,flush=True)
print('downloaded',len(os.listdir('/app/data/lincs_sigs')))

import json,os,requests,concurrent.futures
M=json.load(open('tables/biostudies_files.json'))
OUT='/app/data/raw/biostudies/files'; os.makedirs(OUT,exist_ok=True)
todo=[]
for a,v in M.items():
    if a=='E-GEOD-367': continue
    for f in v['files']:
        name=f['path']
        if not name.endswith('_sample_table.txt'): continue
        dest=os.path.join(OUT,name)
        if os.path.exists(dest) and os.path.getsize(dest)>1000: continue
        todo.append((a,name,dest))
def get(t):
    a,name,dest=t
    try:
        r=requests.get(f'https://www.ebi.ac.uk/biostudies/files/{a}/{name}',timeout=90)
        if r.ok and len(r.content)>1000:
            open(dest,'wb').write(r.content); return (name,len(r.content))
        return (name,'FAIL '+str(r.status_code))
    except Exception as e: return (name,'ERR '+str(e)[:60])
with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
    for r in ex.map(get,todo): print(*r)

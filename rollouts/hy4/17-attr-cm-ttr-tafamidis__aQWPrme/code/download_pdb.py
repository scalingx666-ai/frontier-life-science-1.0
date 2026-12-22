import requests, json, os, concurrent.futures, sys
OUT='/app/data/cif'; os.makedirs(OUT,exist_ok=True)
S=requests.Session()
def fetch(spec):
    pdb,kind=spec
    if kind=='cif': url=f'https://files.rcsb.org/download/{pdb}.cif'; fn=f'{OUT}/{pdb}.cif'
    elif kind=='val':
        mid=pdb[1:3].lower(); url=f'https://files.rcsb.org/pub/pdb/validation_reports/{mid}/{pdb.lower()}/{pdb.lower()}_validation.xml.gz'; fn=f'{OUT}/{pdb}_validation.xml.gz'
    if os.path.exists(fn) and os.path.getsize(fn)>1000: return (pdb,kind,'cached',os.path.getsize(fn))
    try:
        r=S.get(url,timeout=90); r.raise_for_status()
        open(fn,'wb').write(r.content)
        return (pdb,kind,r.status_code,len(r.content))
    except Exception as e: return (pdb,kind,'ERR',str(e))
if __name__=='__main__':
    groups=json.load(open('/app/data/pdb_groups.json'))
    specs=[]
    for kind,ids in groups.items(): specs += [(x,kind) for x in ids]
    with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
        res=list(ex.map(fetch,specs))
    print('n',len(res),'ok',sum(1 for r in res if r[2] in (200,'cached')),'errors',[r for r in res if r[2]=='ERR'])

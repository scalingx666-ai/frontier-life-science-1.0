"""Download selected RCSB mmCIF coordinate files and the WV2 chemical component."""
import os, requests
from concurrent.futures import ThreadPoolExecutor
outdir='/app/data/cif'; os.makedirs(outdir, exist_ok=True)
pdbs=['14CK','14CL','14CM','14CN','8XFD','9WDO','9WDQ','9WDR','9WDT','9WEZ','9W4Q','9W7Y','9W81','9VXP','2VGB','2VGF','2VGG','2VGI','6NN4','6NN5','6NN7','6NN8','9R3I','9RDF','6NN8']
pdbs=sorted(set(pdbs))
def fetch(p):
    path=f'{outdir}/{p}.cif'
    if os.path.exists(path) and os.path.getsize(path)>10000: return p,os.path.getsize(path)
    r=requests.get(f'https://files.rcsb.org/download/{p}.cif',timeout=90); r.raise_for_status()
    open(path,'wb').write(r.content)
    return p,len(r.content)
with ThreadPoolExecutor(max_workers=6) as ex:
    for p,n in ex.map(fetch,pdbs): print(p,n)
r=requests.get('https://files.rcsb.org/ligands/download/WV2.cif',timeout=60)
print('WV2.cif',r.status_code,len(r.content))
open('/app/data/WV2.cif','wb').write(r.content)

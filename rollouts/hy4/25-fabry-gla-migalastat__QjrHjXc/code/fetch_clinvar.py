import json, pathlib, time, requests
base=pathlib.Path('/app/data'); out=base/'clinvar_esummaries'; out.mkdir(exist_ok=True)
ids=(base/'clinvar_gla_all_ids.txt').read_text().split()
for start in range(0,len(ids),200):
    batch=ids[start:start+200]; p=out/f'gla_{start:04d}.json'
    if not p.exists():
        r=requests.post('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',
                        data={'db':'clinvar','id':','.join(batch),'retmode':'json'},timeout=60)
        r.raise_for_status(); p.write_bytes(r.content); time.sleep(.4)
print('batches',len(list(out.glob('*.json'))),'bytes',sum(p.stat().st_size for p in out.glob('*.json')))

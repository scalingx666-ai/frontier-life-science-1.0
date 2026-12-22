"""Fetch raw ClinVar esummary records via NCBI E-utilities (no curated association APIs)."""
import json, time, requests, os
S = requests.Session()
BASE = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils'
OUT = '/app/data'

def esearch(term, retmax=5000):
    r = S.get(f'{BASE}/esearch.fcgi', params={'db':'clinvar','term':term,'retmax':retmax,'retmode':'json'}, timeout=60)
    r.raise_for_status(); d = r.json()['esearchresult']
    return d['count'], d['idlist']

def esummary(ids):
    out = {}
    for i in range(0, len(ids), 100):
        chunk = ids[i:i+100]
        r = S.get(f'{BASE}/esummary.fcgi', params={'db':'clinvar','id':','.join(chunk),'retmode':'json'}, timeout=60)
        r.raise_for_status(); d = r.json()['result']
        for uid in d['uids']: out[uid] = d[uid]
        time.sleep(0.15)
    return out

terms = {
    'PKLR_gene': 'PKLR[gene]',
    'trait_deficiency': '"Deficiency of pyruvate kinase"[trait]',
    'trait_redcell': '"Pyruvate kinase deficiency of red cells"[trait]',
    'trait_hyperactivity': '"Pyruvate kinase hyperactivity"[trait]',
    'PKM_gene': 'PKM[gene]',
}
meta = {}
for name, term in terms.items():
    count, ids = esearch(term)
    meta[name] = {'term':term, 'count':count, 'n_ids':len(ids)}
    recs = esummary(ids)
    json.dump(recs, open(f'{OUT}/clinvar_{name}.json','w'))
    print(name, count, len(ids), len(recs))
    time.sleep(0.3)
count_all, _ = esearch('all[filter]', retmax=0)
meta['all_clinvar'] = {'count':count_all}
json.dump(meta, open(f'{OUT}/clinvar_meta.json','w'), indent=1)

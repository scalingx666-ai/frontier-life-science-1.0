"""Inventory RCSB entries whose polymer entity is cross-referenced to UniProt P30613."""
import json, requests
from concurrent.futures import ThreadPoolExecutor

ids = [r['identifier'] for r in json.load(open('/app/data/rcsb_P30613.json'))['result_set']]
entries = sorted({i.split('_')[0] for i in ids})
S = requests.Session()

def fetch(pdbid):
    r = S.get(f'https://data.rcsb.org/rest/v1/core/entry/{pdbid}', timeout=30)
    r.raise_for_status()
    d = r.json()
    ci = d.get('rcsb_entry_container_identifiers', {})
    info = d.get('rcsb_entry_info', {})
    return {
        'pdb': pdbid,
        'method': d.get('exptl', [{}])[0].get('method'),
        'resolution': info.get('resolution_combined'),
        'polymer_entities': ci.get('polymer_entity_ids'),
        'nonpolymer_entities': ci.get('non_polymer_entity_ids'),
        'nonpolymer_ids': ci.get('non_polymer_comp_ids') or ci.get('nonpolymer_entity_ids'),
        'deposited_polymer_monomer_count': info.get('deposited_polymer_monomer_count'),
        'deposited_nonpolymer_entity_instance_count': info.get('deposited_nonpolymer_entity_instance_count'),
    }

with ThreadPoolExecutor(max_workers=8) as ex:
    out = list(ex.map(fetch, entries))
json.dump(out, open('/app/data/rcsb_inventory.json','w'), indent=1)
print('entries', len(out))
for e in out:
    if e['nonpolymer_entities']:
        print(e['pdb'], e['method'], e['resolution'], e['nonpolymer_entities'], e['deposited_nonpolymer_entity_instance_count'], e['deposited_polymer_monomer_count'])

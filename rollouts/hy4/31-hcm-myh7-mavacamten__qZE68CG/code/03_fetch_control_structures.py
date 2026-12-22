"""Fetch ligand-free and omecamtiv-bound human beta-cardiac myosin controls."""
from __future__ import annotations
import json, time
from common import DATA, get

def save(url, path):
    target=DATA/path
    if target.exists() and target.stat().st_size>100:
        print('cached',path,target.stat().st_size); return
    r=get(url,timeout=180); target.write_bytes(r.content); print('saved',path,len(r.content)); time.sleep(.15)

pdbs=['9YOP','9YRG','9YP4','9YRH']
for pdb in pdbs:
    save(f'https://data.rcsb.org/rest/v1/core/entry/{pdb}',f'entry_{pdb}.json')
    save(f'https://files.rcsb.org/download/{pdb}.cif',f'{pdb}.cif')
    entry=json.loads((DATA/f'entry_{pdb}.json').read_text())
    ids=entry.get('rcsb_entry_container_identifiers',{})
    for entity in ids.get('polymer_entity_ids',[]):
        save(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb}/{entity}',f'entity_{pdb}_{entity}.json')
    for entity in ids.get('non_polymer_entity_ids',[]):
        save(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pdb}/{entity}',f'nonpoly_{pdb}_{entity}.json')
    for emd in ids.get('emdb_ids',[]):
        save(f'https://www.ebi.ac.uk/emdb/api/entry/{emd}',f'{emd}.json')
for emd in ['EMD-73288','EMD-73362','EMD-51719','EMD-51720']:
    save(f'https://www.ebi.ac.uk/emdb/api/entry/{emd}',f'{emd}.json')

import requests,json,pathlib
D=pathlib.Path('/app/data'); D.mkdir(exist_ok=True)
entries=json.load(open(D/'rcsb_osimertinib_inchikey_entries.json'))['result_set']
out=[]
for e in entries:
    pdb=e['identifier'].upper()
    ent=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{pdb}',timeout=30).json()
    nps=ent['rcsb_entry_container_identifiers']['non_polymer_entity_ids']
    for npe in nps:
        ne=requests.get(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pdb}/{npe}',timeout=30).json()
        comp=ne.get('pdbx_entity_nonpoly',{}).get('comp_id')
        if not comp: continue
        cc=requests.get(f'https://data.rcsb.org/rest/v1/core/chemcomp/{comp}',timeout=30).json()
        desc=cc.get('rcsb_chem_comp_descriptor',{})
        syn=[x.get('name') for x in cc.get('rcsb_chem_comp_synonym',[])]
        if desc.get('InChIKey')=='DUYJMQONPNNFPI-UHFFFAOYSA-N':
            row=dict(pdb=pdb,npe=npe,comp=comp,inchikey=desc.get('InChIKey'),formula=cc.get('chem_comp',{}).get('formula'),
                     formula_weight=cc.get('chem_comp',{}).get('formula_weight'),name=cc.get('chem_comp',{}).get('name'),synonyms=syn,
                     resolution=ent.get('rcsb_entry_info',{}).get('resolution_combined'),method=ent.get('exptl',[{}])[0].get('method'))
            out.append(row)
            cif=requests.get(f'https://files.rcsb.org/download/{pdb}.cif',timeout=60).content
            (D/f'{pdb}.cif').write_bytes(cif)
open(D/'osimertinib_pdb_components.json','w').write(json.dumps(out,indent=2))
import pandas as pd
print(pd.DataFrame(out).to_string(index=False))
print('downloaded cif files',len(list(D.glob('*.cif'))))

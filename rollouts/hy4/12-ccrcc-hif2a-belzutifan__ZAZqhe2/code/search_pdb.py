import hashlib
import json
import re
import requests

SEARCH = 'https://search.rcsb.org/rcsbsearch/v2/query'
DATA = 'https://data.rcsb.org/rest/v1/core/'


def search(query):
    response = requests.post(SEARCH, json=query, timeout=30)
    print('HTTP', response.status_code, 'query', json.dumps(query, sort_keys=True))
    if response.status_code == 200:
        result = response.json()
        print('total', result.get('total_count'), 'ids', [item['identifier'] for item in result.get('result_set', [])])
    else:
        print(response.text[:500])
    return response


def entry(query_type, service, value, rows=200):
    parameters = {'value': value}
    if query_type == 'text':
        parameters['attribute'] = service
        parameters['operator'] = 'exact_match'
        service = 'text'
    query = {'query': {'type': 'terminal', 'service': service, 'parameters': parameters},
             'return_type': 'entry',
             'request_options': {'paginate': {'start': 0, 'rows': rows}, 'results_content_type': ['experimental']}}
    return search(query)


print('=== C2.1 RCSB searches ===')
entry('full_text', 'full_text', 'belzutifan')
entry('text', 'rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id', '72Q')
entry('text', 'rcsb_nonpolymer_entity_container_identifiers.chem_ref_def_id', '72Q')
query = {'query': {'type': 'terminal', 'service': 'text', 'parameters': {
    'attribute': 'rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession',
    'operator': 'exact_match', 'value': 'Q99814'}}, 'return_type': 'polymer_entity',
    'request_options': {'paginate': {'start': 0, 'rows': 200}}}
search(query)
query = {'query': {'type': 'group', 'logical_operator': 'and', 'nodes': [
    {'type': 'terminal', 'service': 'text', 'parameters': {'attribute': 'rcsb_entity_source_organism.taxonomy_lineage.id', 'operator': 'exact_match', 'value': '9606'}},
    {'type': 'terminal', 'service': 'text', 'parameters': {'attribute': 'rcsb_entity_source_organism.rcsb_gene_name.value', 'operator': 'exact_match', 'value': 'EPAS1'}}]},
    'return_type': 'entry', 'request_options': {'paginate': {'start': 0, 'rows': 200}}}
search(query)

print('\n=== C2.2 selected entry and chemical-component metadata ===')
for accession in ['7W80', '5UFP', '8CK3', '6D0C']:
    payload = requests.get(DATA + 'entry/' + accession, timeout=30).json()
    identifiers = payload.get('rcsb_entry_container_identifiers', {})
    components = []
    for entity_id in identifiers.get('non_polymer_entity_ids', []):
        component = requests.get(DATA + f'nonpolymer_entity/{accession}/{entity_id}', timeout=30).json()
        components.append((entity_id, component.get('pdbx_entity_nonpoly', {}).get('comp_id')))
    sources = []
    for entity_id in identifiers.get('polymer_entity_ids', []):
        polymer = requests.get(DATA + f'polymer_entity/{accession}/{entity_id}', timeout=30).json()
        source = polymer.get('entity_src_gen', [{}])[0]
        sources.append((entity_id, source.get('pdbx_gene_src_scientific_name'), source.get('pdbx_gene_src_gene'), source.get('pdbx_beg_seq_num'), source.get('pdbx_end_seq_num')))
    print(accession, 'title=', payload.get('struct', {}).get('title'),
          'resolution=', payload.get('rcsb_entry_info', {}).get('resolution_combined'),
          'nonpolymer=', components, 'sources=', sources,
          'binding_affinity=', payload.get('rcsb_binding_affinity'))
for component_id in ['72Q', '86D', 'UXU']:
    payload = requests.get(DATA + 'chemcomp/' + component_id, timeout=30).json()
    print('chemcomp', component_id, 'name=', payload.get('chem_comp', {}).get('name'),
          'formula=', payload.get('chem_comp', {}).get('formula'),
          'InChIKey=', payload.get('rcsb_chem_comp_descriptor', {}).get('InChIKey'),
          'SMILES=', payload.get('rcsb_chem_comp_descriptor', {}).get('SMILES_stereo'),
          'synonyms=', [item['name'] for item in payload.get('rcsb_chem_comp_synonyms', []) if item.get('name')])

print('\n=== C2.3 local PDB header metadata and file hashes ===')
for accession in ['7W80', '5UFP', '8CK3', '6D0C']:
    path = f'structures/{accession}.pdb'
    text = open(path).read()
    lines = [line.rstrip() for line in text.splitlines() if re.match(r'^(HEADER|TITLE|COMPND|SOURCE|DBREF|SEQADV|HET |HETNAM|FORMUL|REMARK   2 RESOLUTION|REMARK   3   (R VALUE|FREE R VALUE))', line)]
    print('###', path, 'sha256=', hashlib.sha256(text.encode()).hexdigest())
    for line in lines:
        print(line)

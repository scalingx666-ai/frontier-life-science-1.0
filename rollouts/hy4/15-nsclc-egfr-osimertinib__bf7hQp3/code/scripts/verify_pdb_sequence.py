import requests,json,pandas as pd
D='/app/data'; R='/app/analysis/results'
uni=''.join(requests.get('https://rest.uniprot.org/uniprotkb/P00533.fasta',timeout=30).text.split('\n')[1:]).strip()
print('UniProt P00533 length',len(uni))
comps=json.load(open(D+'/osimertinib_pdb_components.json'))
rows=[]; subs={}
for c in comps:
 pdb=c['pdb']; j=requests.get(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb}/1',timeout=30).json()
 seq=j['entity_poly']['pdbx_seq_one_letter_code_can'].replace('\n','')
 al=j['rcsb_polymer_entity_align'][0]['aligned_regions'][0]
 eb=int(al['entity_beg_seq_id'])-1; n=int(al['length']); rb=int(al['ref_beg_seq_id'])-1
 es=seq[eb:eb+n]; us=uni[rb:rb+n]
 ident=sum(a==b for a,b in zip(es,us)); mism=[(rb+i+1,us[i],es[i]) for i,(a,b) in enumerate(zip(us,es)) if a!=b]
 subs[pdb]=mism
 rows.append(dict(pdb=pdb,uniprot=j['rcsb_polymer_entity_container_identifiers']['uniprot_ids'][0],
                  aligned_length=len(es),identical=ident,identity_fraction=ident/len(es),mismatches=';'.join(f'{a}{p}{b}' for p,a,b in mism),
                  mutation_annotation=j['rcsb_polymer_entity'].get('pdbx_mutation',''),
                  fragment=j['rcsb_polymer_entity'].get('pdbx_fragment','')))
S=pd.DataFrame(rows); S.to_csv(R+'/pdb_sequence_verification.csv',index=False)
print(S.to_string(index=False))

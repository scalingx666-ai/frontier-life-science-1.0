import requests, json, pandas as pd, pathlib
BASE='https://www.cbioportal.org/api'
OUT=pathlib.Path('/app/data')
STUDY='ccle_broad_2019'
MP_MUT=f'{STUDY}_mutations'; MP_CNA=f'{STUDY}_cna'; MP_RNA=f'{STUDY}_rna_seq_mrna'
SL=f'{STUDY}_sequenced'

def get(path, **params):
    r=requests.get(BASE+path,params=params,timeout=90); r.raise_for_status(); return r.json()

muts=get(f'/molecular-profiles/{MP_MUT}/mutations',entrezGeneId=1956,sampleListId=SL,projection='DETAILED',pageSize=10000)
pd.DataFrame(muts).to_csv(OUT/'ccle_EGFR_mutations.csv',index=False)
for profile,name in [(MP_CNA,'ccle_EGFR_cna.csv'),(MP_RNA,'ccle_EGFR_rna.csv')]:
    data=get(f'/molecular-profiles/{profile}/molecular-data',entrezGeneId=1956,sampleListId=f'{STUDY}_all',projection='DETAILED')
    pd.DataFrame(data).to_csv(OUT/name,index=False)
for sl in [SL,f'{STUDY}_all',f'{STUDY}_cna',f'{STUDY}_rna_seq_mrna']:
    data=get(f'/sample-lists/{sl}')
    print('sample-list',sl,len(data.get('sampleIds',[])))
    (OUT/f'cbio_{sl}.json').write_text(json.dumps(data))
print('mutation calls',len(muts))
print('mutation fields',list(pd.DataFrame(muts).columns))

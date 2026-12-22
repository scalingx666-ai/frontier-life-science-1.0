import json,requests,concurrent.futures,collections
d=json.load(open('/app/data/raw/pubchem_3672_assaysummary.json'))['Table']
cols=d['Columns']['Column']; rows=[r['Cell'] if isinstance(r,dict) else r for r in d['Row']]
i={c:k for k,c in enumerate(cols)}
tg={'P23219','P35354','P05979','Q05769','P79208','O62664','P35355','Q63921','O09114'}
aids=sorted(set(int(r[i['AID']]) for r in rows if r[i['Target Accession']] in tg))
def f(a):
    try:
        x=requests.get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{a}/JSON',timeout=30).json()['PC_AssaySubmit']['assay']['descr']
        return (a,x.get('aid_source',{}).get('db',{}).get('name'))
    except Exception as e: return (a,'ERR')
with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex: res=list(ex.map(f,aids))
json.dump(res,open('tables/assay_sources_all.json','w'),indent=1)
print('n AIDs',len(aids),collections.Counter(x[1] for x in res))
print('non-ChEMBL/BindingDB:',[x for x in res if x[1] not in ('ChEMBL','BindingDB')])

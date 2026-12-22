import json,requests,concurrent.futures
AID=[160237,160899,161005,161496,161655,161679,161680,162150,162151,162309,162632,162645,162666,162671,229957,234481,235527,239787,240795,240796,242201,242224,299909,299910,378690,402402,402403,443725,443726,443727,587448,587449,587450,614601,614602,625243,625244,664057,701505,747932,747933,1125683,1125684,1125685,1125686,492858]
S=requests.Session()
def f(a):
    try:
        d=S.get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{a}/JSON',timeout=30).json()['PC_AssaySubmit']['assay']['descr']
        return (a,d.get('aid_source',{}).get('db',{}).get('name'),d.get('aid_source',{}).get('source_id',{}).get('str'),d.get('name','')[:100],d.get('comment',[])[:2])
    except Exception as e: return (a,'ERR',str(e)[:80],'','')
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex: res=list(ex.map(f,AID))
json.dump(res,open('tables/assay_sources.json','w'),indent=1)
for r in res: print(r[0],'|',r[1],'|',r[2],'|',r[3])

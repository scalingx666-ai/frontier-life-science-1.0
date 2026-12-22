import json,urllib.request,urllib.parse,random,os,time
from concurrent.futures import ThreadPoolExecutor,as_completed
BASE='https://www.ilincs.org/api/'
os.makedirs('ilincs_sig',exist_ok=True)

def api(path,params=None,post=None,timeout=60):
    url=BASE+path
    if params: url+='?'+urllib.parse.urlencode(params)
    data=None
    if post is not None: data=json.dumps(post).encode()
    req=urllib.request.Request(url,data=data,headers={**({'Content-Type':'application/json'} if data else {}),'User-Agent':'Mozilla/5.0 (research; analysis-agent)'})
    for k in range(4):
        try:
            with urllib.request.urlopen(req,timeout=timeout) as r: return json.load(r)
        except Exception as e:
            if k==3: raise
            time.sleep(1+k)

criz=[x for x in json.load(open('ilincs_crizo_meta.json')) if x['libraryid']=='LIB_5']
kd=[x for x in json.load(open('gls_kd_meta.json'))]
random.seed(20261219)
cand=['LINCSCP_'+str(i) for i in random.sample(range(1,143375),700)]
meta=[]
for j in range(0,len(cand),50):
    m=api('SignatureMeta',{'filter':json.dumps({'where':{'signatureid':{'inq':cand[j:j+50]}},'limit':400})})
    meta+=m
null=[x for x in meta if x['libraryid']=='LIB_5' and x['signatureid'] not in {y['signatureid'] for y in criz}]
print('crizotinib',len(criz),'GLS KD',len(kd),'null',len(null),flush=True)
json.dump({'crizotinib':criz,'gls_kd':kd,'null':null},open('signature_sets.json','w'))

allids=[('crizotinib',x['signatureid']) for x in criz]+[('gls_kd',x['signatureid']) for x in kd]+[('null',x['signatureid']) for x in null]
def fetch(item):
    grp,sid=item
    out=f'ilincs_sig/{grp}__{sid}.json.gz'
    if os.path.exists(out): return (sid,'cached')
    try:
        d=api('ilincsR/downloadSignature',post={'sigID':sid,'display':True})
        rows=d['data']['signature']
        import gzip
        with gzip.open(out,'wt') as f: json.dump([(r['Name_GeneSymbol'],r['Value_LogDiffExp'],r['Significance_pvalue']) for r in rows],f)
        return (sid,len(rows))
    except Exception as e: return (sid,'ERR '+str(e)[:100])
with ThreadPoolExecutor(max_workers=6) as ex:
    res=list(ex.map(fetch,allids))
from collections import Counter
print(Counter(str(v)[:12] for _,v in res))
json.dump(res,open('ilincs_fetch_log.json','w'))

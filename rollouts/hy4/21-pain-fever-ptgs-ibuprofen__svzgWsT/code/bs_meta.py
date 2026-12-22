import requests,json,os
ACC=['E-GEOD-34673','E-GEOD-367','E-GEOD-24431','E-GEOD-46546','E-GEOD-67306','E-GEOD-38406','E-GEOD-3366']
os.makedirs('/app/data/raw/biostudies',exist_ok=True)
out={}
for a in ACC:
    d=requests.get(f'https://www.ebi.ac.uk/biostudies/api/v1/studies/{a}',timeout=40).json()
    json.dump(d,open(f'/app/data/raw/biostudies/{a}.json','w'),indent=1)
    title=next((x['value'] for x in d['attributes'] if x['name']=='Title'),'')
    files=[]
    def walk(x):
        if isinstance(x,dict):
            for f in x.get('files',[]):
                for ff in (f if isinstance(f,list) else [f]): files.append(ff)
            for v in x.values(): walk(v)
        elif isinstance(x,list):
            for v in x: walk(v)
    walk(d['section'])
    # sample subsections (type Sample)
    samples=[]
    def ws(x):
        if isinstance(x,dict):
            if x.get('type')=='Sample' or ('Characteristics' in str(x.get('accno',''))): samples.append(x)
            for v in x.values(): ws(v)
        elif isinstance(x,list):
            for v in x: ws(v)
    ws(d['section'])
    out[a]={'title':title,'files':files,'n_samples':len(samples)}
    print('===',a,'|',title[:120])
    print(' n_files',len(files),'n_samples_subsections',len(samples))
    for f in files[:60]: print('   ',f['path'],f['size'],[ (q['name'],q['value'][:60]) for q in f.get('attributes',[])])
    if samples: print(' sample attrs example',[(q['name'],q['value'][:90]) for q in samples[0].get('attributes',[])][:20])
json.dump(out,open('tables/biostudies_files.json','w'),indent=1)

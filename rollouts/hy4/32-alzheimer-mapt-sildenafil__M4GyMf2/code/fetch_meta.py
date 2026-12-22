import json, requests, sys, os
accs = sys.argv[1:]
for acc in accs:
    eacc = 'E-GEOD-' + acc.replace('GSE','')
    try:
        r = requests.get(f'https://www.ebi.ac.uk/biostudies/api/v1/studies/{eacc}', timeout=60)
        if r.status_code != 200:
            print(acc, 'status', r.status_code); continue
        d = r.json()
        json.dump(d, open(f'/app/data/meta/{acc}.json','w'))
        files=[]; attrs=[]; sdrf=None
        def walk(x):
            global sdrf
            if isinstance(x, list):
                for y in x: walk(y)
            elif isinstance(x, dict):
                if x.get('type')=='file': files.append(x)
                if x.get('name')=='Title' or x.get('name')=='Description': attrs.append((x.get('name'),x.get('value')))
                for k,v in x.items():
                    if k in ('subsections','files','links'): walk(v)
        walk(d['section'])
        print('==',acc,'files',len(files))
        for a in attrs[:3]: print('  ',a[0],str(a[1])[:250])
        for f in files[:12]: print('   F',f.get('path'),f.get('size'))
        print('   ... types:', sorted(set(f.get('path','').split('.')[-1] for f in files))[:20])
    except Exception as e: print(acc,'ERR',e)

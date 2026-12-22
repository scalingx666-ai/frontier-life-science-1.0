import requests, json, csv, io, collections

def assay_summary(cid):
    path=f'pubchem_assaysummary_CID{cid}.json'
    try: d=json.load(open(path))
    except FileNotFoundError:
        d=requests.get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/assaysummary/JSON',timeout=60).json()
        json.dump(d,open(path,'w'))
    return d['Table']

def cells(row, cols):
    out=[]
    for c in row.get('Cell',[]):
        out.append(c if isinstance(c,(str,int,float)) else (c.get('String') if 'String' in c else c.get('Number')))
    return dict(zip(cols,out))

summaries={}
for cid in (20469,21700):
    t=assay_summary(cid); cols=t['Columns']['Column']
    rows=[cells(r,cols) for r in t['Row']]; summaries[cid]=rows
    aids=sorted({int(r['AID']) for r in rows})
    nos=[r for r in rows if any(k in ' '.join(str(x) for x in r.values()).lower() for k in ('nitric oxide synthase','nos2','inos'))]
    print('CID',cid,'assay rows',len(rows),'unique AIDs',len(aids),'NOS-keyword rows',len(nos))
    for r in nos:
        if 'Nitric Oxide Synthase' in r.get('Assay Name',''):
            print('  ',{k:r.get(k) for k in ['AID','Activity Outcome','Target Accession','Assay Name']})
    json.dump(aids,open(f'pubchem_CID{cid}_aids.json','w'))
for gid,label in [(4843,'human NOS2'),(2908,'human NR3C1/GR')]:
    d=requests.get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/target/geneid/{gid}/aids/JSON',timeout=60).json()
    g=set(d['IdentifierList']['AID'])
    print('target',label,'GeneID',gid,'AIDs',len(g))
    for cid in (20469,21700):
        a=set(json.load(open(f'pubchem_CID{cid}_aids.json')))
        print('  CID',cid,'overlap',sorted(a&g))
    json.dump(sorted(g),open(f'pubchem_geneid{gid}_aids.json','w'))
# raw CSV results for individual AIDs
for aid in (625160,1346849,1961807):
    r=requests.get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/CSV',timeout=120)
    open(f'pubchem_AID{aid}.csv','wb').write(r.content)
    rows=list(csv.DictReader(io.StringIO(r.text)))
    print('AID',aid,'rows',len(rows),'outcomes',dict(collections.Counter(x['PUBCHEM_ACTIVITY_OUTCOME'] for x in rows)))
    for x in rows:
        if x.get('PUBCHEM_CID') in ('20469','21700'):
            print('  match',{k:v for k,v in x.items() if v not in ('',None) and k in
              ['PUBCHEM_CID','PUBCHEM_ACTIVITY_OUTCOME','Standard Type','Standard Text Value','Standard Relation','Standard Value','Standard Units','pKi_min','pKi_max','Type','Action','Activity Comment']})

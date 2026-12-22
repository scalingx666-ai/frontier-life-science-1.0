import gzip,glob,os,io,json,time
import numpy as np,pandas as pd,requests
# metadata
t=gzip.open('GSE125050_series_matrix.txt.gz','rt').read().splitlines()
def row(k):
    for l in t:
        if l.startswith('!'+k+'\t'):
            return [x.strip('"') for x in l.split('\t')[1:]]
    return None
gsm=row('Sample_geo_accession'); title=row('Sample_title')
chars=[row('Sample_characteristics_ch1')]
# there are multiple repeated characteristic rows; parse them all
chunks=[l for l in t if l.startswith('!Sample_characteristics_ch1\t')]
meta=pd.DataFrame({'gsm':gsm,'title':title},index=gsm)
for c in chunks:
    v=[x.strip('"') for x in c.split('\t')[1:]]
    keys={x.split(': ')[0] for x in v}
    assert len(keys)==1,(keys,v[:3])
    k=list(keys)[0]
    meta[k]=[x.split(': ',1)[1] for x in v]
print(meta.shape,meta.columns.tolist())
print(meta['cell type'].value_counts().to_dict(),meta['diagnosis'].value_counts().to_dict(),meta['braak.score'].value_counts().to_dict())
roman={'0':0,'I':1,'II':2,'III':3,'IV':4,'V':5,'VI':6}
meta['braak']=meta['braak.score'].map(roman)
meta['age']=pd.to_numeric(meta['expired_age'].replace('>90','90'),errors='coerce')
meta['pmi']=pd.to_numeric(meta['pmi'],errors='coerce')
meta['apoe4']=meta['apoe'].apply(lambda s: s.count('4') if isinstance(s,str) else np.nan)
meta['cell']=meta['cell type']
meta['dx']=meta['diagnosis']
meta.to_csv('tables/gse125050_meta.csv')

# expression matrix
files=sorted(glob.glob('gse125050/*.tsv.gz'))
print('files',len(files))
d={}
for f in files:
    g=os.path.basename(f).split('_')[0]
    x=pd.read_csv(f,sep='\t',comment='#',index_col=0)
    d[g]=x['VALUE']
E=pd.DataFrame(d)
print('E',E.shape,'NA',E.isna().sum().sum(),'min',E.min().min(),'max',E.max().max())
E.to_pickle('gse125050_nrpkm.pkl')
ids=[str(i) for i in E.index]
# map Entrez IDs to symbols in batches
mp={}
for j in range(0,len(ids),800):
    batch=ids[j:j+800]
    for k in range(4):
        try:
            r=requests.post('https://mygene.info/v3/query',data={'q':','.join(batch),'scopes':'entrezgene','fields':'symbol'},timeout=60)
            if r.status_code==200:
                for x in r.json():
                    if 'symbol' in x: mp[x['query']]=x['symbol']
                break
        except Exception as e: pass
        time.sleep(2)
    print('mapped',j+len(batch),'cum',len(mp),flush=True)
json.dump(mp,open('gse125050_entrez_symbol.json','w'))
print('symbols mapped',len(mp),'of',len(ids),'GLS', [k for k,v in mp.items() if v=='GLS'])

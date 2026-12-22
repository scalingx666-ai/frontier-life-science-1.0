import glob,os,json,pandas as pd,numpy as np,csv,sqlite3
F='/app/data/raw/biostudies/files'
files=sorted(glob.glob(F+'/*_sample_table.txt'))
print('files',len(files))
by={}
for f in files:
    key=os.path.basename(f).split('_')[0]
    by.setdefault(key,[]).append(f)
# sample table format check
for k,v in list(by.items())[:3]:
    d=pd.read_csv(v[0],sep='\t',nrows=5); print(k,d.columns.tolist(),d.head(2).values.tolist())
# annotation
c1=sqlite3.connect('/app/data/raw/annot/mogene10sttranscriptcluster.db/inst/extdata/mogene10sttranscriptcluster.sqlite')
c2=sqlite3.connect('/app/data/raw/annot/org.Mm.eg.db/inst/extdata/org.Mm.eg.sqlite')
probes=dict(c1.execute('select probe_id,gene_id from probes'))
sym=dict(c2.execute('select g.gene_id,gi.symbol from genes g join gene_info gi on g._id=gi._id'))
ann={str(k):sym.get(str(v)) if v else None for k,v in probes.items()}
print('probes',len(probes),'with symbol',sum(x is not None for x in ann.values()))
json.dump(ann,open('tables/probe2symbol.json','w'))
# build matrix for affy-130 studies (ID_REF numeric ~103xxxxx)
studies={'E-GEOD-34673':range(853043,853065),'E-GEOD-46546':range(1132096,1132106),'E-GEOD-67306':list(range(1644124,1644144))}
for s,gsmrange in studies.items():
    ff=[f for f in files if os.path.basename(f).split('_')[0] in ['GSM'+str(g) for g in gsmrange]]
    ss=[]
    for f in ff:
        d=pd.read_csv(f,sep='\t')
        ss.append(d.set_index(d.columns[0]).iloc[:,0].rename(os.path.basename(f).split('_')[0]))
    M=pd.concat(ss,axis=1)
    M.to_csv(f'tables/expr_{s}.csv.gz')
    print('===',s,'shape',M.shape,'n probes mapped',M.index.isin(ann).sum() if all(isinstance(i,str) for i in M.index) else M.index.astype(str).isin(ann).sum())
    print('  value quantiles',np.round(np.nanquantile(M.values,[0,.01,.25,.5,.75,.99,1]),3),'col means',np.round(M.mean().values,3)[:5])

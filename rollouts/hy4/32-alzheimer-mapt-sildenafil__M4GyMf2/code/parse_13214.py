import gzip, csv, pandas as pd, numpy as np, re
f='/app/data/ftp/GSE13214_family.soft.gz'
plat={}; samples={}; cur=None; mode=None; header=None
with gzip.open(f,'rt',errors='replace') as fh:
    for l in fh:
        if l.startswith('!platform_table_begin'): mode='plat'; header=fh.readline().rstrip('\n').split('\t'); continue
        if l.startswith('!platform_table_end'): mode=None; continue
        if l.startswith('^SAMPLE'): cur=l.split('= ')[1].strip(); samples[cur]={'meta':{},'rows':[]}; continue
        if l.startswith('!sample_table_begin'): mode='sample'; header=fh.readline().rstrip('\n').split('\t'); continue
        if l.startswith('!sample_table_end'): mode=None; continue
        if mode=='plat':
            p=l.rstrip('\n').split('\t')
            if len(p)>=10: plat[int(p[0])]=dict(zip(header,p))
        elif mode=='sample':
            p=l.rstrip('\n').split('\t')
            if len(p)>=6: samples[cur]['rows'].append((int(p[0]),p[5]))
        elif cur and l.startswith('!Sample_'):
            p=l.rstrip('\n').split(' = ',1)
            if len(p)==2: samples[cur]['meta'].setdefault(p[0],[]).append(p[1])
print('platform entries',len(plat),'samples',len(samples),'rows first',len(next(iter(samples.values()))['rows']))
P=pd.DataFrame.from_dict(plat,orient='index')
P.to_csv('/app/analysis/tables/GSE13214_platform.csv',index=False)
print('MAPT in platform',P[P.GenName.astype(str).str.upper()=='MAPT'][['ID','GenName','Annot']].to_string(index=False))
# assemble
vals={}
for s,d in samples.items():
    v={k:float(x) if x not in ('null','','NA') else np.nan for k,x in d['rows']}
    vals[s]=v
V=pd.DataFrame(vals)
print('V',V.shape,'nonnull median',V.notna().sum().median())
# metadata
rows=[]
for s,d in samples.items():
    m=d['meta']
    title=m.get('!Sample_title',[''])[0]
    ch1=m.get('!Sample_characteristics_ch1',[''])[0]; ch2=m.get('!Sample_characteristics_ch2',[''])[0]
    char=ch1 if 'braak' in ch1 else ch2
    def grab(k):
        mm=re.search(k+r':\s*([^\s]+)',char); return mm.group(1) if mm else None
    rows.append(dict(gsm=s,title=title,group=title.split('_')[0],subject=re.search(r'_(\d+)_',title).group(1) if re.search(r'_(\d+)_',title) else None,
                     tissue='hippocampus' if 'hippocampus' in title else 'frontal_cortex',rep=title[-4:],braak=grab('braak'),cerad=grab('CERAD'),cdr=grab('CDR'),gender=grab('Gender'),age=grab('Age'),char=char,cy3_test=('braak' in ch1)))
M=pd.DataFrame(rows)
print(M.groupby(['group','tissue']).size().to_dict())
print(M.groupby('group')[['braak','cerad','cdr']].first())
print('cy3_test by rep',M.groupby('rep').cy3_test.mean().to_dict())
M.to_csv('/app/analysis/tables/GSE13214_samples.csv',index=False)
V.to_pickle('/app/data/GSE13214_values.pkl')
# dye-swap sign consistency
pairs=M.groupby(['group','subject','tissue']).gsm.apply(list)
cs=[]
for k,(a,b) in pairs.items():
    x=V[a]; y=V[b]; ok=x.notna()&y.notna()
    cs.append(np.corrcoef(x[ok],y[ok])[0,1])
print('dye-swap raw correlations mean',np.mean(cs),'median',np.median(cs),'range',min(cs),max(cs))

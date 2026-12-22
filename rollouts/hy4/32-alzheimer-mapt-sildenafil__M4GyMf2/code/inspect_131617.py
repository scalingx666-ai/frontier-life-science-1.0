import gzip, pandas as pd, openpyxl, re
f='/app/data/ftp/GSE131617_GPL5175_matrix.gz'
meta={}; start=None
with gzip.open(f,'rt') as fh:
    for i,l in enumerate(fh):
        if l.startswith('!series_matrix_table_begin'): start=i; break
        if l.startswith('!Sample_'):
            p=l.rstrip('\n').split('\t'); meta.setdefault(p[0],[]).append([v.strip('"') for v in p[1:]])
print('table starts line',start)
for k,v in meta.items():
    if any(x in k for x in ['title','geo_accession','characteristics','description','data_row_count']):
        print(k,len(v),'x',len(v[0]),'first',v[0][:5])
titles=meta['!Sample_title'][0]
print('n samples',len(titles))
print('unique braak',sorted(set(re.search(r'stage_(\w+)',t).group(1) for t in titles)))
print('regions',sorted(set(re.search(r'_(\w+) \(gene-level\)',t).group(1) for t in titles)))
df=pd.read_csv(f,sep='\t',skiprows=start+1,compression='gzip',low_memory=False)
print('table',df.shape,'cols',list(df.columns[:4]),'last',list(df.columns[-3:]))
print(df.head(3).to_string()[:600])
df.to_pickle('/app/data/GSE131617_genelevel.pkl')
# subject info
w=openpyxl.load_workbook('/app/data/ftp/GSE131617_subject_info.xlsx',read_only=True)
sh=w['Supple_Table_S8']
for i,row in enumerate(sh.iter_rows(values_only=True),1):
    if i<=15 or i>75: print('XLS',i,str(row)[:400])

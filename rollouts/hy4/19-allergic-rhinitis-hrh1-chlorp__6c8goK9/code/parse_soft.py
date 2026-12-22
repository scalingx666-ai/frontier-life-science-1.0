import gzip,re,pandas as pd,sys
path=sys.argv[1]; out=sys.argv[2]
lines=gzip.open(path,'rt',errors='replace').read().splitlines()
rows=[]; current=None
for line in lines:
 if line.startswith('^SAMPLE'):
  if current: rows.append(current)
  current={'geo_accession':line.split('=')[1].strip()}
 elif current is not None:
  if line.startswith('!Sample_characteristics_ch1'):
   k,v=line.split('=',1)[1].strip().split(':',1); current[k.strip()]=v.strip()
  elif line.startswith('!Sample_title'): current['title']=line.split('=',1)[1].strip()
  elif line.startswith('!Sample_description'): current.setdefault('descriptions',[]).append(line.split('=',1)[1].strip())
if current: rows.append(current)
df=pd.DataFrame(rows)
df.to_csv(out,index=False)
print('n samples',len(df)); print(df.columns.tolist()); print(df.head().to_string(index=False))

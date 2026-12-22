import pandas as pd, sys, re
tables=pd.read_html('/app/analysis/data/WO2010075238A1.html')
print('n tables',len(tables))
for i,t in enumerate(tables):
    s=' '.join(map(str,t.columns))+' '+' '.join(map(str,t.head(3).values.flatten()))
    if re.search(r'cAMP|IC50|Ki|Kd|Antibody|SEQ ID',s,re.I):
        print('=== table',i,t.shape,'cols',list(t.columns)[:12])
        print(t.head(6).to_string()[:1200])

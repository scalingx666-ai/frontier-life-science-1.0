import csv, io, time, pathlib, requests
import pandas as pd
base=pathlib.Path('/app/data')
out=base/'pubchem_assays'; out.mkdir(exist_ok=True)
df=pd.read_csv(base/'pubchem_assaysummary.tsv',sep='\t')
aids=[1467,2100,2101,2107,2108,2109,2112,2113,2115,240897,240937,243638,243639,243640,243641,243650,243651,
      2590,2671,36831,466666,466667,466668,466669,466670,466671,466672,466673,488404,488405,488407,488413,
      488414,488417,488419,489426,731623,1330595,1330603,1330604,1330605,1330606,1330607,1330608,1330609,
      1435344,1435345,1435348,1435368,1440004,1737129,1802833,
      731624,731625,731626,731627,731628,731629,731630,731632]
rows=[]; errors=[]
for aid in aids:
    p=out/f'AID{aid}.csv'
    if not p.exists():
        u=f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/CSV'
        r=requests.get(u,timeout=60)
        if r.status_code!=200:
            errors.append((aid,r.status_code,r.text.strip()[:150])); continue
        p.write_bytes(r.content); time.sleep(.20)
    rd=list(csv.reader(io.StringIO(p.read_text(errors='replace'))))
    cols=rd[0]
    first=next((i for i,r in enumerate(rd) if r and r[0].isdigit()),len(rd))
    for data in rd[first:]:
        d=dict(zip(cols,data))
        if d.get('PUBCHEM_CID')=='176077':
            rec={'AID':aid,'Assay Name':df.loc[df.AID==aid,'Assay Name'].iloc[0]}
            rec.update(d); rows.append(rec)
res=pd.DataFrame(rows)
res.to_csv(base/'migalastat_assay_result_rows.tsv',sep='\t',index=False)
print('requested AIDs',len(aids),'retrieved',sum((out/f'AID{a}.csv').exists() for a in aids),'errors',errors)
print('migalastat result rows',len(res),'AIDs with hits',res.AID.nunique() if len(res) else 0)
print('AIDs with no CID row',sorted(set(aids)-set(res.AID)))
show=['AID','PUBCHEM_SID','PUBCHEM_ACTIVITY_OUTCOME','PubChem Standard Value','Standard Type','Standard Relation','Standard Value','Standard Units','PUBCHEM_ASSAYDATA_COMMENT']
pd.set_option('display.max_colwidth',60)
print(res[[c for c in show if c in res]].to_string(index=False))

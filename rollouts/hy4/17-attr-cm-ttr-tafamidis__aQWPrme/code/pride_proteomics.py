import pandas as pd, numpy as np, json, collections
p='/app/data/QuantificationMatrices.xlsx'
x=pd.ExcelFile(p); sheets=x.sheet_names
rows=[]
for s in sheets:
    d=pd.read_excel(p,sheet_name=s)
    d=d[d['Contaminant']==False].copy()
    d['Area']=pd.to_numeric(d['Area'],errors='coerce')
    d=d.sort_values('Area',ascending=False).reset_index(drop=True)
    total=d['Area'].sum()
    ttr=d[d['Accession'].astype(str).str.contains('P02766',regex=False)]
    apcs=d[d['Accession'].astype(str).str.contains('P02743',regex=False)]
    ig=d[d['Description'].astype(str).str.contains('Immunoglobulin',case=False,regex=False)]
    r={'sample':s,'n_proteins':len(d),'total_area':float(total),
       'top1':d.iloc[0]['Accession'],'top1_desc':str(d.iloc[0]['Description'])[:60],
       'ttr_present':bool(len(ttr)),'ttr_area':float(ttr['Area'].iloc[0]) if len(ttr) else 0.0,
       'ttr_rank':int(ttr.index[0]+1) if len(ttr) else None,'ttr_fraction':float(ttr['Area'].iloc[0]/total) if len(ttr) else 0.0,
       'ttr_coverage':float(ttr['Coverage'].iloc[0]) if len(ttr) else None,
       'ttr_unique_peptides':int(ttr['# Unique Peptides'].iloc[0]) if len(ttr) else 0,
       'ttr_psms':int(ttr['# PSMs'].iloc[0]) if len(ttr) else 0,
       'ttr_empai':float(ttr['emPAI'].iloc[0]) if len(ttr) else None,
       'apcs_present':bool(len(apcs)),'apcs_area':float(apcs['Area'].iloc[0]) if len(apcs) else 0.0,
       'ig_area_fraction':float(ig['Area'].sum()/total) if len(ig) else 0.0,
       'ig_top_desc':str(ig.iloc[0]['Description'])[:70] if len(ig) else None}
    rows.append(r)
df=pd.DataFrame(rows)
print('=== PXD082501: 28 Congo-red-captured endomyocardial biopsies, protein intensity matrices ===')
print('samples',len(df),'median noncontaminant proteins',df['n_proteins'].median())
print('TTR (P02766) detected',int(df['ttr_present'].sum()),'/',len(df),'with median unique peptides',df[df.ttr_present]['ttr_unique_peptides'].median(),
      'median coverage',round(df[df.ttr_present]['ttr_coverage'].median(),1),'median PSMs',df[df.ttr_present]['ttr_psms'].median())
print('APCS (amyloid P component) detected',int(df['apcs_present'].sum()),'/',len(df))
high=df[df['ttr_fraction']>=0.10]; low=df[df['ttr_fraction']<0.10]
print('\nTTR-dominant samples (>=10% noncontaminant MS area):',len(high),list(high['sample']))
print('TTR rank in dominant samples',high['ttr_rank'].tolist(),'fraction range',round(high['ttr_fraction'].min(),3),round(high['ttr_fraction'].max(),3))
print('TTR-low/absent samples',len(low),'TTR detected',int(low['ttr_present'].sum()),'max fraction',round(low['ttr_fraction'].max(),4))
print('median Ig area fraction TTR-high',round(high['ig_area_fraction'].median(),3),'TTR-low',round(low['ig_area_fraction'].median(),3))
print('median APCS area (all)',round(df['apcs_area'].median()/1e9,2),'e9')
print('\n=== per-sample summary ===')
for r in rows:
    print(r['sample'],'TTR',r['ttr_present'],'rank',r['ttr_rank'],'frac',round(r['ttr_fraction'],3),
          'uniq',r['ttr_unique_peptides'],'PSMs',r['ttr_psms'],'cov',round(r['ttr_coverage'],1) if r['ttr_coverage'] else None,
          'empai',r['ttr_empai'],'top1',r['top1'],'Igfrac',round(r['ig_area_fraction'],3))
df.to_csv('/app/analysis/proteomics_summary.csv',index=False)
json.dump(rows,open('/app/data/proteomics_summary.json','w'),indent=1)
print('\n=== top protein in TTR-low samples (negative controls) ===')
for r in low.to_dict('records'):
    print(r['sample'],r['top1'],r['top1_desc'],'Ig frac',round(r['ig_area_fraction'],3))

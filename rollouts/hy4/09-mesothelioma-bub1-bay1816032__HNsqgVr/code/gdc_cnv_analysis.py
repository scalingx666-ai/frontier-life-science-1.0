import glob,json,numpy as np,pandas as pd
from scipy import stats
mapid=json.load(open('gdc_cnv_wf_map.json'))
rows=[]
for fn in glob.glob('/app/data/TCGA_MESO_CNV/*/*.txt'):
 fid=fn.split('/')[-2]; case=mapid.get(fid)
 df=pd.read_csv(fn,sep='\t')
 df['Chromosome']=df.Chromosome.astype(str).str.replace('chr','',regex=False)
 df=df[df.Chromosome.isin([str(i) for i in range(1,23)])].copy()
 df['len']=df.End-df.Start+1
 df['alt']=df.Segment_Mean.abs()>0.2
 df['broad_alt']=df.alt & (df.len>=5_000_000)
 total=df.len.sum(); alt=df.loc[df.alt,'len'].sum(); broad=df.loc[df.broad_alt,'len'].sum()
 rows.append(dict(file_id=fid,case=case,n_segments=len(df),n_broad_alt=int(df.broad_alt.sum()),genome_covered_Mb=total/1e6,
  fraction_alt=alt/total,fraction_broad_alt=broad/total,weighted_abs_log2=(np.abs(df.Segment_Mean)*df.len).sum()/total))
r=pd.DataFrame(rows)
print('n files',len(r),'n cases',r.case.nunique(),'duplicate cases',r.case.duplicated().sum())
print(r[['n_segments','n_broad_alt','genome_covered_Mb','fraction_alt','fraction_broad_alt','weighted_abs_log2']].describe().to_string())
print('\ncorrelations among burden metrics');print(r[['fraction_alt','fraction_broad_alt','weighted_abs_log2','n_broad_alt']].corr().to_string())
r.to_csv('TCGA_MESO_CNV_burden.csv',index=False)
json.dump({'n_cases':int(r.case.nunique()),'median_fraction_alt':float(r.fraction_alt.median()),'median_fraction_broad_alt':float(r.fraction_broad_alt.median()),'median_weighted_abs_log2':float(r.weighted_abs_log2.median()),'cases_with_broad_alt':int((r.fraction_broad_alt>0).sum())},open('TCGA_MESO_CNV_summary.json','w'),indent=2)

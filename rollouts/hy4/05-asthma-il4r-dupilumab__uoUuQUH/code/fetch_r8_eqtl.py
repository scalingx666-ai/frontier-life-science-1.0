import duckdb, time, os
con=duckdb.connect(); con.execute("INSTALL httpfs; LOAD httpfs;")
base='https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats/'
datasets={'eqtl_r8_GTEx10_blood':'QTS000015/QTD000356/QTD000356.cc.parquet',
 'eqtl_r8_GTEx10_lung':'QTS000015/QTD000271/QTD000271.all.parquet',
 'eqtl_r8_Th2':'QTS000026/QTD000454/QTD000454.all.parquet',
 'eqtl_r8_CD4_BLUEPRINT':'QTS000002/QTD000031/QTD000031.all.parquet',
 'eqtl_r8_Th1':'QTS000026/QTD000449/QTD000449.all.parquet'}
for name,rel in datasets.items():
    out=f'/app/analysis/tables/{name}.IL4R.tsv'
    if os.path.exists(out):
        print('cached',name); continue
    url=base+rel; t=time.time()
    q="""SELECT * FROM read_parquet(?) WHERE molecular_trait_id='ENSG00000077238'
          AND chromosome='16' AND position BETWEEN 26200000 AND 28500000"""
    try:
        df=con.execute(q,[url]).df()
        df.to_csv(out,sep='\t',index=False)
        print(name,df.shape,'secs',round(time.time()-t,1),'min p',df.pvalue.min() if len(df) else None,flush=True)
    except Exception as e:
        print(name,'ERR',str(e)[:300],flush=True)

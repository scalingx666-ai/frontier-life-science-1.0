import pysam,pandas as pd,os
cols=['molecular_trait_id','chromosome','position','ref','alt','variant','ma_samples','maf','pvalue','beta','se','type','ac','an','r2','molecular_trait_object_id','gene_id','median_tpm','rsid']
datasets={'QTS000001':['QTD000001'],'QTS000002':['QTD000021','QTD000031'],'QTS000015':['QTD000311','QTD000316','QTD000356'],'QTS000019':['QTD000373'],'QTS000021':['QTD000384'],'QTS000059':['QTD001067']}
os.makedirs('tables/eqtl',exist_ok=True)
for qts,qtds in datasets.items():
    for qtd in qtds:
        out=f'tables/eqtl/{qtd}_TYK2.tsv'
        if os.path.exists(out): continue
        url=f'https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/{qts}/{qtd}/{qtd}.all.tsv.gz'
        try:
            tb=pysam.TabixFile(url)
            rows=[r for r in tb.fetch('19',10300000,10450000) if r.split('\t')[0]=='ENSG00000105397']
            df=pd.DataFrame([r.split('\t') for r in rows],columns=cols)
            for c in ['position','maf','pvalue','beta','se','ac','an']: df[c]=pd.to_numeric(df[c],errors='coerce')
            df.to_csv(out,sep='\t',index=False)
            print(qtd,'TYK2 eQTL rows',len(df),'min p',df.pvalue.min(),'rs34536443 p',df[df.rsid=='rs34536443'].pvalue.tolist(),flush=True)
        except Exception as e: print(qtd,'ERR',repr(e),flush=True)

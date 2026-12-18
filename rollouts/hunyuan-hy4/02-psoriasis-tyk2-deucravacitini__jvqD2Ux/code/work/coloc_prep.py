import pandas as pd, glob, numpy as np
fin=pd.read_csv('tables/finngen_R10_psoriasis_TYK2region.tsv',sep='\t')
fin['key']=fin.chrom.astype(str)+":"+fin.pos.astype(str)+":"+fin.ref+":"+fin.alt
for f in sorted(glob.glob('tables/eqtl/*_TYK2.tsv')):
    e=pd.read_csv(f,sep='\t')
    e['key']='19:'+e.position.astype(str)+':'+e.ref+':'+e.alt
    ov=e.merge(fin[['key','rsids','pval','beta','sebeta','af_alt']],on='key',suffixes=('_eqtl','_gwas'))
    print(f.split('/')[-1],'eqtl rows',len(e),'overlap with GWAS',len(ov),'top eQTL beta,p,rsid',e.sort_values('pvalue')[['rsid','variant','beta','se','pvalue']].head(2).values.tolist(),'min joint', ov.pvalue.min() if len(ov) else None)

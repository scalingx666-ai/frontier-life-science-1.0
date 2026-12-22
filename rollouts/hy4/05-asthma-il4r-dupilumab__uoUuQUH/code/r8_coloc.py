"""Colocalization with eQTL Catalogue r8 (GTEx v10 etc.) and asthma GWAS."""
import pandas as pd, numpy as np
from locus_analysis import load_gwas, harmonize, coloc, abf
from scipy.stats import norm
T='/app/analysis/tables/'
IL4R='ENSG00000077238'
def load_r8(name):
    d=pd.read_csv(T+name+'.IL4R.tsv',sep='\t',low_memory=False)
    d=d[d.type=='SNP'].drop_duplicates(subset=['position','ref','alt'])
    d=d.rename(columns={'position':'pos','pvalue':'p','beta':'b','se':'se','ref':'OA','alt':'EA'})
    d['EA']=d['alt'] if 'alt' in d else d['EA']
    return d[['pos','EA','OA','rsid','p','b','se','maf']].dropna(subset=['p','b','se'])
names=['eqtl_r8_GTEx10_blood','eqtl_r8_GTEx10_lung','eqtl_r8_Th2','eqtl_r8_CD4_BLUEPRINT','eqtl_r8_Th1']
gwas={n:load_gwas(n) for n in ['asthma_GBMI','asthma_MVP']}
eqtls={n:load_r8(n) for n in names}
print('N variants',{k:len(v) for k,v in eqtls.items()})
print('min p',{k:float(v.p.min()) for k,v in eqtls.items()})
print('lead variants:')
for k,v in eqtls.items(): print(k, v.nsmallest(3,'p')[['pos','EA','OA','rsid','p','b','se']].to_string(index=False))
rec=[]
for en,e in eqtls.items():
  for gn,g in gwas.items():
    d=harmonize(e,g)
    d.to_csv(f'{T}harmonized_r8_{en}_{gn}.tsv',sep='\t',index=False)
    for lo,hi,label in [(27313462-100000,27365558+100000,'gene+-100kb'),(27000000,28000000,'1Mb'),(26200000,28500000,'full_cis')]:
        w=d[(d.pos>=lo)&(d.pos<=hi)]
        pp,_=coloc(w)
        rec.append(dict(eqtl=en,gwas=gn,window=label,n=len(w),**{f'H{i}':pp[i] for i in range(5)}))
r=pd.DataFrame(rec); r.to_csv(T+'coloc_ABF_r8.tsv',sep='\t',index=False)
pd.set_option('display.width',250)
print(r.to_string(index=False,float_format=lambda x:f'{x:.4g}'))

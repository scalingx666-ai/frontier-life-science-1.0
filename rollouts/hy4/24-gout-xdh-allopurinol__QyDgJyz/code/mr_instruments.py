import pandas as pd,gzip,numpy as np
p='/app/data/raw/GCST90319904.tsv.gz'
cols=['chromosome','base_pair_location','effect_allele','other_allele','beta','standard_error','effect_allele_frequency','p_value','variant_id','ci_lower','ci_upper']
chunks=pd.read_csv(p,sep='\t',chunksize=500000,compression='gzip',dtype={'chromosome':str,'effect_allele':str,'other_allele':str})
hits=[]; total=0
for c in chunks:
 total+=len(c); c['p_value']=pd.to_numeric(c.p_value,errors='coerce')
 hits.append(c[c.p_value<5e-8])
d=pd.concat(hits,ignore_index=True)
for x in ['beta','standard_error','effect_allele_frequency']: d[x]=pd.to_numeric(d[x],errors='coerce')
d=d[(d.effect_allele.str.len()==1)&(d.other_allele.str.len()==1)&~(((d.effect_allele=='A')&(d.other_allele=='T'))|((d.effect_allele=='T')&(d.other_allele=='A'))|((d.effect_allele=='C')&(d.other_allele=='G'))|((d.effect_allele=='G')&(d.other_allele=='C')))]
d=d[(d.effect_allele_frequency>0.01)&(d.effect_allele_frequency<0.99)&np.isfinite(d.beta)&np.isfinite(d.standard_error)]
print('total rows',total,'p<5e-8',sum(len(x) for x in hits),'clean SNPs',len(d),' chromosomes',d.chromosome.value_counts().sort_index().to_dict())
d['F']=(d.beta/d.standard_error)**2; print('min F',d.F.min(),'median F',d.F.median(),'max F',d.F.max())
d.to_csv('/app/analysis/tables/urate_instruments_raw.tsv',sep='\t',index=False)
print(d.sort_values('p_value').head(15)[['chromosome','base_pair_location','effect_allele','other_allele','beta','standard_error','effect_allele_frequency','p_value','F']].to_string(index=False))

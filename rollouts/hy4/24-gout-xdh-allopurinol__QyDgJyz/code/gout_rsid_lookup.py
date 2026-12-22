import pandas as pd,sys
x=pd.read_csv('/app/analysis/tables/urate_instruments_distance_clumped.tsv',sep='\t')
keys={(int(r.chromosome),int(r.base_pair_location)) for _,r in x.iterrows()}
rows=[]
with open('/app/data/raw/GCST90428600.tsv') as fh:
    hdr=fh.readline().rstrip('\n').split('\t')
    for line in fh:
        z=line.rstrip('\n').split('\t')
        if len(z)<9: continue
        try: k=(int(z[0]),int(z[1]))
        except ValueError: continue
        if k in keys:
            d=dict(zip(hdr,z)); d['key']=f'{k[0]}:{k[1]}'; rows.append(d)
t=pd.DataFrame(rows)
t.to_csv('/app/analysis/tables/gout_instrument_rows.tsv',sep='\t',index=False)
print('raw gout lines matched by chr:pos',len(t),'unique',t.key.nunique() if len(t) else 0,'of',len(keys))
if len(t): print(t[['key','effect_allele','other_allele','beta','standard_error','effect_allele_frequency','p_value','rs_id']].head(20).to_string(index=False))

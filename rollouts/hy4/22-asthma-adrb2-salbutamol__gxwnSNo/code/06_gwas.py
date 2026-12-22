import gzip, pandas as pd, numpy as np
p='gwas/GCST007799.h.tsv.gz'
LO,HI=148726611,148928623  # ADRB2 GRCh38 148826611-148828623 +/- 100 kb
rows=[]; total=0; gws=0; minp=1.0; rsids={}
with gzip.open(p,'rt') as f:
    h=f.readline().rstrip('\n').split('\t')
    ip=h.index('p_value'); ic=h.index('hm_chrom'); ipos=h.index('hm_pos'); ir=h.index('hm_rsid')
    for line in f:
        v=line.rstrip('\n').split('\t'); total+=1
        try: pv=float(v[ip])
        except: continue
        if pv<5e-8: gws+=1
        if pv<minp: minp=pv
        if v[ir] in ('rs1042713','rs1042714'): rsids[v[ir]]=dict(zip(h,v))
        if v[ic]=='5' and LO<=int(v[ipos])<=HI: rows.append(dict(zip(h,v)))
print('total variants',total,'genome-wide significant (p<5e-8)',gws,'min p',minp)
reg=pd.DataFrame(rows); reg['p_value']=pd.to_numeric(reg['p_value'],errors='coerce'); reg['hm_pos']=pd.to_numeric(reg['hm_pos'])
print('ADRB2 +/-100kb variants',len(reg),'min p',reg.p_value.min(),'n p<5e-8',int((reg.p_value<5e-8).sum()))
print('Bonferroni threshold for regional tests',0.05/len(reg),'regional min p / threshold',reg.p_value.min()/(0.05/len(reg)))
print('\ntop 10 regional variants')
print(reg.nsmallest(10,'p_value')[['hm_rsid','hm_pos','hm_effect_allele','hm_other_allele','hm_odds_ratio','hm_beta','p_value']].to_string(index=False))
print('\nADRB2 coding variants present:',{k:{f:v.get(f) for f in ['hm_rsid','hm_pos','hm_effect_allele','hm_other_allele','hm_odds_ratio','p_value','n']} for k,v in rsids.items()})
reg.to_csv('tables/gwas_adrb2_region.csv',index=False)

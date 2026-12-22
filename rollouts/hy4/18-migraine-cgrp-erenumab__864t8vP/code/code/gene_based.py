"""Gene-based aggregation of UK Biobank exome-wide migraine sumstats (GCST90077745, GRCh38),
calibrated empirically against all GENCODE protein-coding genes."""
import gzip, json, csv
import numpy as np, pandas as pd
from scipy.stats import norm, chi2
gtf='/app/analysis/data/gencode.v47.gtf.gz'
genes={}
with gzip.open(gtf,'rt') as f:
    for line in f:
        if line.startswith('#'): continue
        v=line.rstrip('\n').split('\t')
        if v[2]!='gene': continue
        attr=dict(x.strip().split(' ',1) for x in v[8].split(';') if x.strip() and ' ' in x.strip())
        name=attr.get('gene_name','').replace('"',''); typ=attr.get('gene_type','').replace('"','')
        if typ=='protein_coding':
            genes[name]=(v[0].replace('chr',''),int(v[3]),int(v[4]))
print('n protein coding genes',len(genes))
cols=['chromosome','base_pair_location','odds_ratio','standard_error','p_value','effect_allele_frequency','Name']
d=pd.read_csv('/app/analysis/data/GCST90077745.tsv.gz',sep='\t',usecols=cols,dtype={'chromosome':str})
print('n variants',len(d),'chrom',sorted(d.chromosome.unique())[:30])
d=d[(d.p_value>0)&(d.standard_error>0)&np.isfinite(d.standard_error)&np.isfinite(d.odds_ratio)]
d['z']=np.log(d.odds_ratio)/d.standard_error
print('after QC',len(d),'median EAF',d.effect_allele_frequency.median())
# assign variants to gene bodies +/- 10kb (bin via chromosome)
res=[]
bychr={c:g for c,g in d.groupby('chromosome')}
for name,(c,s,e) in genes.items():
    g=bychr.get(c)
    if g is None: continue
    m=g[(g.base_pair_location>=s-10000)&(g.base_pair_location<=e+10000)]
    if len(m)<1: continue
    z=m.z.values; p=m.p_value.values; maf=m.effect_allele_frequency.values
    # Stouffer with sqrt(n) (assumes independence; rare variants approximately independent)
    Z=z.sum()/np.sqrt(len(z))
    # weighted Stouffer by rare-variant weight Beta(MAF;1,25)
    w=np.exp(-np.abs(np.log10(np.maximum(maf,1e-7)))*0+1)*0+1  # placeholder
    from scipy.stats import beta
    w=beta.pdf(np.clip(maf,1e-7,0.5),1,25)
    Zw=(w*z).sum()/np.sqrt((w**2).sum())
    # Fisher combination of one-sided p in the direction of the majority? use two-sided chi2
    X=-2*np.log(np.clip(p,1e-300,1)).sum()
    res.append((name,c,s,e,len(m),float(Z),float(norm.sf(abs(Z))*2),float(Zw),float(norm.sf(abs(Zw))*2),float(chi2.sf(X,2*len(m))),float(np.min(p)),float(np.min(maf))))
r=pd.DataFrame(res,columns=['gene','chrom','start','end','nvar','Z','p_Z','Zw','p_Zw','p_fisher','minp','minmaf'])
r.to_csv('/app/analysis/results/gene_based_exome.tsv',sep='\t',index=False)
print('genes with >=1 variant',len(r))
for g in ['CALCA','CALCB','CALCRL','RAMP1','RAMP2','RAMP3','CALCR','LRP1']:
    x=r[r.gene==g]
    if len(x):
        v=x.iloc[0]
        rankZ=int((r.p_Z<=v.p_Z).sum()); rankZw=int((r.p_Zw<=v.p_Zw).sum())
        print('===',g,'nvar',v.nvar,'minp',v.minp,'minmaf',v.minmaf,'Z',round(v.Z,2),'p_Z',v.p_Z,'rank',rankZ,'/',len(r),
              'Zw',round(v.Zw,2),'p_Zw',v.p_Zw,'rank_w',rankZw,'p_fisher',v.p_fisher)
    else: print('===',g,'no variants')
# empirical calibration matched on nvar decile
r['dec']=pd.qcut(r.nvar,10,labels=False,duplicates='drop')
out={}
for g in ['CALCA','CALCB','CALCRL','RAMP1']:
    x=r[r.gene==g]
    if len(x)==0: continue
    v=x.iloc[0]; same=r[r.dec==v.dec]
    out[g]={'nvar':int(v.nvar),'dec':int(v.dec),'n_matched':len(same),'minp':v.minp,
            'p_Z':v.p_Z,'emp_p_minp':float((same.minp<=v.minp).mean()),'emp_p_Z':float((same.p_Z<=v.p_Z).mean())}
print('=== empirical calibration'); print(json.dumps(out,indent=1))
json.dump(out,open('/app/analysis/results/gene_based_calibration.json','w'),indent=1)

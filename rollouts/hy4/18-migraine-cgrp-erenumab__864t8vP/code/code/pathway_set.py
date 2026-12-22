"""Empirical pathway-set test: is the CGRP gene set (CALCA, CALCRL, RAMP1) enriched for migraine
association beyond matched random 3-locus sets? Uses 100-kb bin min-p empirical calibration."""
import numpy as np, pandas as pd, json
from scipy.stats import chi2
b=pd.read_csv('/app/analysis/results/bins100kb.tsv',sep='\t')
counts=b.nsnp.values; dec=np.digitize(counts,np.quantile(counts,np.arange(.1,1,.1)))
b['dec']=dec
emp=np.empty(len(b))
for d in np.unique(dec):
    ix=np.where(dec==d)[0]; v=b.minp.values[ix]
    for j,i in enumerate(ix): emp[i]=(v<=v[j]).mean()
b['emp']=emp
def stat(ix): return float(-2*np.log(np.clip(b.emp.values[ix],1e-6,1)).sum())
def pstat(ix): return float(chi2.sf(stat(ix),2*len(ix)))
loci={'CALCA':(11,149),'CALCRL':(2,1873),'RAMP1':(2,2378),'RAMP2':(17,427),'RAMP3':(7,451),'CALCR':(7,935),'LRP1':(12,571)}
idx={g:int(b[(b.chrom==c)&(b.bin==n)].index[0]) for g,(c,n) in loci.items()}
print('per-locus empirical p',{g:round(float(b.emp.values[i]),5) for g,i in idx.items()})
targets=['CALCA','CALCRL','RAMP1']
obs=stat([idx[g] for g in targets]); print('Fisher chi2 for 3-gene set',obs,'parametric p',pstat([idx[g] for g in targets]))
rng=np.random.default_rng(0); null=np.array([stat(rng.choice(len(b),3,replace=False)) for _ in range(50000)])
print('permutation empirical p',float((null>=obs).mean()),'null median',float(np.median(null)))
for t in [['CALCA'],['CALCA','CALCRL'],['CALCRL','RAMP1'],['RAMP2','RAMP3','CALCR']]:
    ii=[idx[g] for g in t]; null2=np.array([stat(rng.choice(len(b),len(t),replace=False)) for _ in range(20000)])
    print('set',t,'stat',round(stat(ii),2),'param p',round(pstat(ii),6),'emp p',round(float((null2>=stat(ii)).mean()),5))
json.dump({'per_locus_emp':{g:float(b.emp.values[i]) for g,i in idx.items()},'obs_stat':obs,'perm_p':float((null>=obs).mean())},open('/app/analysis/results/pathway_set.json','w'),indent=1)

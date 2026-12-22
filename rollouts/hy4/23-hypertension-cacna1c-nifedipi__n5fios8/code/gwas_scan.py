#!/usr/bin/env python3
"""Stream Evangelou et al. BP GWAS summary statistics; quantify polygenicity and CACNA1C locus."""
import gzip, sys, json, math, os
from collections import defaultdict

GENE=(2079952,2802108); FLANK=100000; CHR='12'
files={'SBP':'/app/data/gwas/full_Evangelou_30224653_SBP.txt.gz',
       'DBP':'/app/data/gwas/full_Evangelou_30224653_DBP.txt.gz',
       'PP':'/app/data/gwas/Evangelou_30224653_PP.txt.gz'}
out={}
for trait,path in files.items():
    sig_bins={}; n=0; nsig=0; minp=(1,None); region=[]; p_zero=0
    with gzip.open(path,'rt') as f:
        header=f.readline()
        for line in f:
            a=line.rstrip('\n').split(' ')
            if len(a)!=9: continue
            marker,a1,a2,freq,beta,se,p,nss,neff=a
            try: p=float(p); freq=float(freq); beta=float(beta); se=float(se)
            except ValueError: continue
            n+=1
            if p==0: p_zero+=1; p=1e-300
            if p<minp[0]: minp=(p,marker)
            c,pos,typ=marker.split(':'); pos=int(pos)
            if p<5e-8:
                nsig+=1; bin=(c,pos//1000000)
                if bin not in sig_bins or p<sig_bins[bin]['P']:
                    sig_bins[bin]={'P':p,'MarkerName':marker,'CHR':c,'POS':pos,'A1':a1,'A2':a2,
                                  'Freq1':freq,'Effect':beta,'StdErr':se,
                                  'var':2*freq*(1-freq)*beta*beta}
            if c==CHR and GENE[0]-FLANK<=pos<=GENE[1]+FLANK:
                region.append((marker,pos,a1,a2,freq,beta,se,p,nss,neff))
    # approximate additive variance from strongest variant in each 1-Mb bin
    ranked=sorted(sig_bins.items(),key=lambda kv:kv[1]['P'])
    var_total=sum(v['var'] for _,v in sig_bins.items())
    for rank,(b,v) in enumerate(ranked,1): v['rank_by_P']=rank; v['bin']=f'{b[0]}:{b[1]}Mb'
    local=min(region,key=lambda x:x[7])
    local_bins={k:v for k,v in sig_bins.items() if k[0]==CHR and 1<=k[1]<=3}
    out[trait]={'file':os.path.basename(path),'header':header.strip(),'nvariants':n,'p_zero':p_zero,
                'n_genomewide_significant':nsig,'n_1Mb_bins_with_signal':len(sig_bins),
                'min_p':minp[0],'min_p_marker':minp[1],
                'sum_binned_lead_additive_variance_mmHg2':var_total,
                'top10_bins':[v for k,v in ranked[:10]],
                'CACNA1C_local_lead':{'MarkerName':local[0],'POS':local[1],'A1':local[2],'A2':local[3],
                    'Freq1':local[4],'Effect_mmHg':local[5],'StdErr':local[6],'P':local[7],
                    'CI95':[local[5]-1.96*local[6],local[5]+1.96*local[6]],'n':int(local[8]),
                    'var_mmHg2':2*local[4]*(1-local[4])*local[5]**2},
                'n_region_variants':len(region),
                'CACNA1C_nearby_significant_bins':{f'{k[0]}:{k[1]}Mb':v for k,v in local_bins.items()}}
    with gzip.open(f'/app/analysis/gwas_CACNA1C_{trait}.tsv.gz','wt') as g:
        g.write('MarkerName\tPOS\tA1\tA2\tFreq1\tEffect_mmHg\tStdErr\tP\tN\tNeff\n')
        for r in region: g.write('\t'.join(map(str,r))+'\n')
    print(trait,'done',n,nsig,len(sig_bins),'local',local[:8],flush=True)
json.dump(out,open('/app/analysis/gwas_scan.json','w'),indent=2)

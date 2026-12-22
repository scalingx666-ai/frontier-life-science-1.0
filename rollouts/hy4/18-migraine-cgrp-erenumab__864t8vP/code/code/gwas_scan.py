"""Stream migraine GWAS summary statistics (GWAS Catalog harmonised GCST90000016, GRCh38)."""
import csv
import gzip, math, json, sys
import numpy as np
from collections import defaultdict, Counter
f='/app/analysis/data/GCST90000016.h.tsv.gz'
coords=json.load(open('/app/analysis/results/gene_coords.json'))
wins={g:(int(d['seq_region_name']),int(d['start'])-250000,int(d['end'])+250000) for g,d in coords.items()}
regional=defaultdict(list)
bins=defaultdict(lambda: [0, 1.0])  # (chr, 100kb bin) -> [n, min_p]
gws=[]; n=0; n_nan=0; chi=[]; n_or=0; n_se=0; n_eaf=0
with gzip.open(f,'rt') as fh:
    head=fh.readline().rstrip('\r\n').split('\t')
    idx={k:i for i,k in enumerate(head)}
    for line in fh:
        v=line.rstrip('\r\n').split('\t')
        n+=1
        try: c=int(v[idx['chromosome']]); pos=int(v[idx['base_pair_location']]); p=float(v[idx['p_value']])
        except: n_nan+=1; continue
        if not (0<p<=1): n_nan+=1; continue
        if v[idx['odds_ratio']] not in ('NA','','.'): n_or+=1
        if v[idx['standard_error']] not in ('NA','','.'): n_se+=1
        if v[idx['effect_allele_frequency']] not in ('NA','','.'): n_eaf+=1
        b=(c,pos//100000); bins[b][0]+=1
        if p<bins[b][1]: bins[b][1]=p
        if p<5e-8: gws.append((c,pos,p,v[idx['variant_id']],v[idx['rsid']],v[idx['odds_ratio']]))
        if n%2==0: chi.append(p)
        for g,(cc,lo,hi) in wins.items():
            if c==cc and lo<=pos<=hi:
                regional[g].append((pos,p,v[idx['variant_id']],v[idx['rsid']],v[idx['effect_allele']],v[idx['other_allele']],v[idx['odds_ratio']]))
print('HEADER',head)
print('n_variants',n,'bad',n_nan,'n_or_filled',n_or,'n_se_filled',n_se,'n_eaf_filled',n_eaf)
print('n_genomewide_sig',len(gws),'n_bins_100kb',len(bins))
# genomic inflation from median chi-square
from scipy.stats import chi2
lam=chi2.ppf(0.5,1)/chi2.ppf(1-2*np.median(chi),1) if False else np.median(chi2.isf(np.array(chi[:200000]),1))/chi2.ppf(0.5,1)
print('lambda_GC_median',round(float(lam),3))
# clump genome-wide significant variants +/-250kb
gws.sort()
clumps=[]
for x in gws:
    if clumps and x[0]==clumps[-1][0][0] and x[1]-clumps[-1][0][1]<=500000: clumps[-1].append(x)
    else: clumps.append([x])
print('n_independent_gws_loci_500kb',len(clumps))
leads=[min(c,key=lambda x:x[2]) for c in clumps]
print('top10_leads',[(x[0],x[1],x[2],x[3]) for x in sorted(leads,key=lambda x:x[2])[:10]])
for g in wins:
    r=regional[g]; r.sort(key=lambda x:x[1]);
    print('=== locus',g,'window',wins[g],'n_snps',len(r),'n_gws',sum(1 for x in r if x[1]<5e-8),
          'min_p',r[0][1] if r else None,'lead',r[0][2:] if r else None)
    print('  top5',[(x[0],x[1],x[2],x[6]) for x in r[:5]])
# bin rank (matched by SNP count decile)
arr=[(k[0],k[1],v[0],v[1]) for k,v in bins.items()]
counts=np.array([x[2] for x in arr]); dec=np.digitize(counts,np.quantile(counts,np.arange(.1,1,.1)))
with open('/app/analysis/results/bins100kb.tsv','w',newline='') as o:
    w=csv.writer(o,delimiter='\t'); w.writerow(['chrom','bin','nsnp','minp'])
    for x in sorted(arr): w.writerow(x)
with open('/app/analysis/results/clump_leads.tsv','w',newline='') as o:
    w=csv.writer(o,delimiter='\t'); w.writerow(['chrom','pos','p','variant_id','rsid','or'])
    for x in sorted(leads,key=lambda x:x[2]): w.writerow([x[0],x[1],x[2],x[3],x[4],x[5]])
res={}
for g,(c,lo,hi) in wins.items():
    cbin=(int(coords[g]['start'])+int(coords[g]['end']))//2//100000
    cb=(c,cbin)
    avail=[x for x in arr if x[0]==c and abs(x[1]-cbin)<=3]
    if not avail: continue
    cbin=min(avail,key=lambda x:abs(x[1]-cbin))[1]; cb=(c,cbin)
    pmin=bins[(c,cbin)][1]
    d=dec[[i for i,x in enumerate(arr) if x[0]==c and x[1]==cbin][0]]
    same=[x for i,x in enumerate(arr) if dec[i]==d]
    emp=sum(1 for x in same if x[3]<=pmin)/len(same)
    res[g]={'bin':cbin,'bin_nsnps':bins[(c,cbin)][0],'bin_min_p':pmin,'decile':int(d),
            'n_matched_bins':len(same),'empirical_p':emp,
            'rank_of_bin_minp':1+sum(1 for x in same if x[3]<pmin)}
print('=== bin-level empirical calibration'); print(json.dumps(res,indent=1))
json.dump({'n':n,'n_gws':len(gws),'n_loci':len(clumps),'lambda':float(lam),'binres':res},open('/app/analysis/results/gwas_scan.json','w'),indent=1)
# save regional rows
import csv
for g,r in regional.items():
    with open('/app/analysis/results/regional_'+g+'.tsv','w',newline='') as o:
        w=csv.writer(o,delimiter='\t'); w.writerow(['pos','p','variant_id','rsid','ea','oa','or']); w.writerows(r)

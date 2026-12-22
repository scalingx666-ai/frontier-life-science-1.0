"""Stream UKB migraine GWAS (GCST90468142, GRCh37, GWAS-SSF v1.0, n=394626)."""
import gzip, csv, json
import numpy as np
from collections import defaultdict
from scipy.stats import chi2
f='/app/analysis/data/GCST90468142.tsv.gz'
coords=json.load(open('/app/analysis/results/gene_coords.json'))
# GRCh38 gene coords -> GRCh37 lift via Ensembl REST? use dbSNP-free approximate: fetch mapping separately
lift=json.load(open('/app/analysis/results/lift_coords.json'))
wins={g:(int(d['seq_region_name']),int(d['start'])-250000,int(d['end'])+250000) for g,d in lift.items()}
regional=defaultdict(list); bins=defaultdict(lambda:[0,1.0]); gws=[]
n=0; chi=[]
with gzip.open(f,'rt') as fh:
    head=fh.readline().rstrip('\r\n').split('\t'); idx={k:i for i,k in enumerate(head)}
    for line in fh:
        v=line.rstrip('\r\n').split('\t'); n+=1
        try: c=int(v[idx['chromosome']]); pos=int(v[idx['base_pair_location']]); p=float(v[idx['p_value']])
        except: continue
        if not (0<p<=1): continue
        bins[(c,pos//100000)][0]+=1
        if p<bins[(c,pos//100000)][1]: bins[(c,pos//100000)][1]=p
        if p<5e-8: gws.append((c,pos,p,v[idx['variant_id']],v[idx['rs_id']],v[idx['beta']]))
        if n%2==0: chi.append(p)
        for g,(cc,lo,hi) in wins.items():
            if c==cc and lo<=pos<=hi:
                regional[g].append((pos,p,v[idx['variant_id']],v[idx['rs_id']],v[idx['effect_allele']],v[idx['other_allele']],v[idx['beta']],v[idx['standard_error']]))
print('HEADER',head); print('n_variants',n,'n_gws',len(gws),'n_bins',len(bins))
lam=np.median(chi2.isf(np.array(chi[:200000]),1))/chi2.ppf(0.5,1); print('lambda_GC',round(float(lam),3))
gws.sort(); clumps=[]
for x in gws:
    if clumps and x[0]==clumps[-1][0][0] and x[1]-clumps[-1][0][1]<=500000: clumps[-1].append(x)
    else: clumps.append([x])
print('n_independent_loci',len(clumps))
for g in wins:
    r=regional[g]; r.sort(key=lambda x:x[1])
    print('=== locus',g,'window',wins[g],'n_snps',len(r),'n_gws',sum(1 for x in r if x[1]<5e-8),
          'min_p',r[0][1] if r else None,'lead',r[0][2:] if r else None)
    print('  top5',[(x[0],x[1],x[2],x[6]) for x in r[:5]])
    with open('/app/analysis/results/UKB_regional_'+g+'.tsv','w',newline='') as o:
        w=csv.writer(o,delimiter='\t'); w.writerow(['pos','p','variant_id','rsid','ea','oa','beta','se']); w.writerows(r)
arr=[(k[0],k[1],v[0],v[1]) for k,v in bins.items()]
counts=np.array([x[2] for x in arr]); dec=np.digitize(counts,np.quantile(counts,np.arange(.1,1,.1)))
with open('/app/analysis/results/UKB_bins100kb.tsv','w',newline='') as o:
    w=csv.writer(o,delimiter='\t'); w.writerow(['chrom','bin','nsnp','minp'])
    for x in sorted(arr): w.writerow(x)
res={}
for g,(c,lo,hi) in wins.items():
    cbin=(int(lift[g]['start'])+int(lift[g]['end']))//2//100000
    avail=[x for x in arr if x[0]==c and abs(x[1]-cbin)<=3]
    if not avail: continue
    cbin=min(avail,key=lambda x:abs(x[1]-cbin))[1]
    pmin=bins[(c,cbin)][1]
    d=dec[[i for i,x in enumerate(arr) if x[0]==c and x[1]==cbin][0]]
    same=[x for i,x in enumerate(arr) if dec[i]==d]
    res[g]={'bin':cbin,'bin_nsnps':bins[(c,cbin)][0],'bin_min_p':pmin,'decile':int(d),
            'n_matched_bins':len(same),'empirical_p':sum(1 for x in same if x[3]<=pmin)/len(same),
            'rank_of_bin_minp':1+sum(1 for x in same if x[3]<pmin)}
print('=== bin-level empirical calibration'); print(json.dumps(res,indent=1))
json.dump({'n':n,'n_gws':len(gws),'n_loci':len(clumps),'lambda':float(lam),'binres':res},open('/app/analysis/results/UKB_gwas_scan.json','w'),indent=1)

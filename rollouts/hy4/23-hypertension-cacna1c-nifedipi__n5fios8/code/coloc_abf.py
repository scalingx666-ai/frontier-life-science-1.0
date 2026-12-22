#!/usr/bin/env python3
"""ABF colocalization of BP GWAS and GTEx_v10 arterial CACNA1C eQTL summary statistics."""
import gzip, json, math, os
import numpy as np
from scipy.special import logsumexp
import pysam

OFFSET=109166
EQTL={'QTD000131':'artery_aorta','QTD000141':'artery_tibial','QTD000251':'heart_atrial_appendage'}
GENE='ENSG00000151067'
cols=['molecular_trait_id','chromosome','position','ref','alt','variant','ma_samples','maf','pvalue','beta','se','type','ac','an','r2','molecular_trait_object_id','gene_id','median_tpm','rsid']

def fetch_eqtl(qtd):
    u=f'https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/{qtd}/{qtd}.all.tsv.gz'
    f=pysam.TabixFile(u)
    rows=[]
    for line in f.fetch('12',1900000,2900000):
        a=line.split('\t')
        if a[0]==GENE: rows.append(dict(zip(cols,a)))
    with open(f'/app/analysis/eqtl_CACNA1C_{qtd}.tsv','w') as o:
        o.write('\t'.join(cols)+'\n')
        for r in rows: o.write('\t'.join(r[c] for c in cols)+'\n')
    return rows

def read_gwas(trait):
    rows=[]
    with gzip.open(f'/app/analysis/gwas_CACNA1C_{trait}.tsv.gz','rt') as f:
        h=f.readline().rstrip().split('\t')
        for line in f:
            a=dict(zip(h,line.rstrip().split('\t')))
            rows.append({'pos37':int(a['POS']),'A1':a['A1'].upper(),'A2':a['A2'].upper(),
                         'f1':float(a['Freq1']),'beta':float(a['Effect_mmHg']),'se':float(a['StdErr']),
                         'p':float(a['P']),'n':int(a['N']),'marker':a['MarkerName']})
    bypos={}
    for r in rows: bypos.setdefault(r['pos37']-OFFSET,r)  # key is GRCh38 position
    return rows,bypos

def sdY_estimate(rows):
    vals=[r['se']*math.sqrt(2*r['n']*r['f1']*(1-r['f1'])) for r in rows if 0<r['f1']<1]
    return float(np.median(vals))

def log_abf(beta,se,W):
    V=se*se
    return 0.5*math.log(V/(V+W)) + beta*beta*W/(2*V*(V+W))

def coloc(shared,Wg,We,p1=1e-4,p2=1e-4,p12=1e-5):
    g=np.array([x['beta_g'] for x in shared]); sg=np.array([x['se_g'] for x in shared])
    e=np.array([x['beta_e'] for x in shared]); se=np.array([x['se_e'] for x in shared])
    lg=np.array([log_abf(b,s,Wg) for b,s in zip(g,sg)])
    le=np.array([log_abf(b,s,We) for b,s in zip(e,se)])
    l1=math.log(p1)+logsumexp(lg); l2=math.log(p2)+logsumexp(le)
    sumg=logsumexp(lg); sume=logsumexp(le)
    # H3: two distinct causal variants; subtract diagonal shared-variant term
    l3=math.log(p1*p2)+sumg+sume+np.log1p(-math.exp(logsumexp(lg+le)-sumg-sume))
    l4=math.log(p12)+logsumexp(lg+le)
    ls=np.array([math.log(1-p1-p2-p1*p2-p12),l1,l2,l3,l4])
    pp=np.exp(ls-logsumexp(ls))
    pip=np.exp(lg+le-logsumexp(lg+le))
    best=int(np.argmax(pip))
    return {'H0':pp[0],'H1':pp[1],'H2':pp[2],'H3':pp[3],'H4_coloc':pp[4],
            'top_shared_variant':shared[best]['variant'],'top_shared_PIP':float(pip[best])}

def harmonize(eqtls,gwas_bypos):
    shared=[]; dropped=defaultdict(int)
    for r in eqtls:
        pos=int(r['position']); g=gwas_bypos.get(pos)
        if not g: dropped['not_in_gwas']+=1; continue
        alleles={g['A1'],g['A2']}
        if {r['ref'],r['alt']}!=alleles: dropped['allele_mismatch']+=1; continue
        altfreq=float(r['ac'])/float(r['an'])
        fa=g['f1'] if g['A1']==r['alt'] else 1-g['f1']
        if abs(altfreq-fa)>0.10: dropped['freq_mismatch']+=1; continue
        beta_g=g['beta'] if g['A1']==r['alt'] else -g['beta']
        shared.append({'variant':r['variant'],'pos38':pos,'pos37':pos+OFFSET,
                       'ref':r['ref'],'alt':r['alt'],'rsid':r['rsid'],
                       'beta_g':beta_g,'se_g':g['se'],'p_g':g['p'],
                       'beta_e':float(r['beta']),'se_e':float(r['se']),'p_e':float(r['pvalue']),
                       'altfreq_eqtl':altfreq,'altfreq_gwas':fa,'median_tpm':float(r['median_tpm'])})
    # deduplicate by variant (rsid aliases can duplicate rows)
    seen={}; uniq=[]
    for x in shared:
        if x['variant'] not in seen: seen[x['variant']]=1; uniq.append(x)
        else: dropped['duplicate']+=1
    return uniq,dict(dropped)

from collections import defaultdict
out={'offset_GRCh38_to_GRCh37':OFFSET,'eqtl_datasets':EQTL,'traits':{}}
E={q:fetch_eqtl(q) for q in EQTL}
G={t:read_gwas(t) for t in ['SBP','DBP','PP']}
sdY={t:sdY_estimate(G[t][0]) for t in G}
out['sdY_from_SE_and_N_median_mmHg']=sdY
for t,(rows,bypos) in G.items():
    out['traits'][t]={'n_region_gwas_variants':len(rows),'tissues':{}}
    Wg=(0.15*sdY[t])**2
    for q,label in EQTL.items():
        shared,dropped=harmonize(E[q],bypos)
        res=coloc(shared,Wg,0.15**2)
        res['n_eqtl_variants']=len(E[q]); res['n_shared_variants']=len(shared); res['dropped']=dropped
        res['W_gwas']=Wg; res['W_eqtl']=0.15**2
        res['min_p_gwas']=min(x['p_g'] for x in shared); res['min_p_eqtl']=min(x['p_e'] for x in shared)
        # sensitivity to prior variance on both traits
        res['H4_sensitivity']={f'Wg_{a:.3g}_We_{b:.3g}':coloc(shared,(a*sdY[t])**2,b**2)['H4_coloc']
                               for a in [0.05,0.15,0.3] for b in [0.05,0.15,0.3]}
        # Wald ratio at top coloc variant (BP beta / expression beta, oriented to ALT)
        x=next(s for s in shared if s['variant']==res['top_shared_variant'])
        res['top_variant']=x
        res['wald_ratio_mmHg_per_normalized_expression']=x['beta_g']/x['beta_e']
        out['traits'][t]['tissues'][label]=res
        print(t,label,'shared',len(shared),'H4',round(res['H4_coloc'],4),'top',res['top_shared_variant'],flush=True)
json.dump(out,open('/app/analysis/coloc_abf.json','w'),indent=2,default=float)

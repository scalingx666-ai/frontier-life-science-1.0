"""Allele-direction concordance across migraine cohorts at the CALCA/CALCB locus."""
import csv, json
import numpy as np
from scipy.stats import binomtest
def read(f,delim='\t'):
    return list(csv.DictReader(open(f),delimiter=delim))
rows=[]
# rs1003194: unifying lead of the 102,084-case meta-analysis (GRCh37 chr11:15126085)
coh=[]
a=read('/app/analysis/results/regional_CALCA.tsv')
for r in a:
    if r['rsid']=='rs1003194': coh.append(('GCST90000016 (513,266 multiethnic)','G','A',np.log(float(r['or'])),float(r['p'])))
b=read('/app/analysis/results/UKB_regional_CALCA.tsv')
for r in b:
    if r['rsid']=='rs1003194': coh.append(('GCST90468142 (UKB 394,626)','G','A',float(r['beta']),float(r['p'])))
c=read('/app/analysis/results/finngen_R11_CALCA.tsv')
for r in c:
    if r['rsids']=='rs1003194': coh.append(('FinnGen R11','G','A',float(r['beta']),float(r['pval'])))  # alt=G, ref=A
d=[l.split() for l in open('/app/analysis/data/MIG_MA_MO_123loci.txt') if l.startswith('75 ')]
if d:
    v=d[0]; coh.append(('102,084-case meta (123-locus table)','G','A',-float(v[8]),float(v[10])))  # EA=A beta=+0.034 => G effect negative
print('rs1003194 G-allele log-odds effect per cohort:')
for x in coh: print(' ',x[0],round(x[3],4),'p=',x[4])
n=len(coh); neg=sum(x[3]<0 for x in coh)
print('concordant negative G-allele effects',neg,'/',n,'one-sided sign test p',binomtest(neg,n,0.5,alternative='greater').pvalue)
# rs1496162 (Choquet lead)
e=[]
for r in a:
    if r['rsid']=='rs1496162': e.append(('GCST90000016',np.log(float(r['or'])),float(r['p'])))
for r in b:
    if r['rsid']=='rs1496162': e.append(('GCST90468142',float(r['beta']),float(r['p'])))
for r in c:
    if r['rsids']=='rs1496162': e.append(('FinnGen R11',float(r['beta']),float(r['pval'])))
print('rs1496162 G-allele effects',[(x[0],round(x[1],4),x[2]) for x in e],'n concordant positive',sum(x[1]>0 for x in e),'/',len(e))
print('rs1003194 (meta) subtype betas: MA',d[0][12],'MO',d[0][16],'P_MA',d[0][14],'P_MO',d[0][18])

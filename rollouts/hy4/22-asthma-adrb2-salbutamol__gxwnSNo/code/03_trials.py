import json, math, csv
import numpy as np
from scipy import stats

def outcome(nct, match):
    d=json.load(open(f'trials/{nct}.json'))
    om=d['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
    for o in om:
        if match.lower() in o.get('title','').lower(): return d,o
    raise ValueError(match)

def measure(o):
    out={}
    for c in (o.get('classes') or []):
        for cat in (c.get('categories') or []):
            for m in (cat.get('measurements') or []):
                out[m['groupId']]={k:(float(m[k]) if m.get(k) not in (None,'') and k not in ('groupId',) else m.get(k)) for k in ('value','lowerLimit','upperLimit','spread')}
    return out

def se_from(m,disp):
    if disp and 'Confidence Interval' in str(disp): return (m['upperLimit']-m['lowerLimit'])/(2*1.96), 'CI-derived SE'
    if disp in ('Standard Error','STANDARD_ERROR') or 'Standard Error' in str(disp): return m['spread'],'posted SE'
    if disp=='Standard Deviation': return None,'posted SD'
    return None,'unknown'

def contrast(lab,g1,g2,m1,m2,se1,se2):
    diff=m1['value']-m2['value']
    se=math.sqrt(se1**2+se2**2)
    z=diff/se
    p=2*stats.norm.sf(abs(z))
    print(f'  {lab}: {m1["value"]:.3f} vs {m2["value"]:.3f} -> diff {diff:.3f}, approx SE {se:.3f}, z {z:.2f}, two-sided p {p:.3g}, 95% CI [{diff-1.96*se:.3f},{diff+1.96*se:.3f}]')
    return dict(contrast=lab,g1=g1,g2=g2,mean1=m1['value'],mean2=m2['value'],diff=diff,se=se,z=z,p=p,ci=[diff-1.96*se,diff+1.96*se])

rows=[]
def add(nct,trigger,endpoint,**kw):
    kw.update(nct=nct,trigger=trigger,endpoint=endpoint); rows.append(kw)

# 1. Randomized placebo-controlled exercise challenge (albuterol 180 mcg)
d,o=outcome('NCT01791972','Maximum Percentage Fall')
m=measure(o); disp=o.get('dispersionType'); print('== NCT01791972 exercise challenge, max % fall FEV1 (lower is better),',disp)
se1,_=se_from(m['OG000'],disp); se2,_=se_from(m['OG001'],disp)
r=contrast('albuterol - placebo','OG000','OG001',m['OG000'],m['OG001'],se1,se2)
add('NCT01791972','exercise','max % fall FEV1',design='randomized crossover, quadruple masked, n=38',effect=r['diff'],se=r['se'],p=r['p'],ci=r['ci'],note='own z-test of posted means +/- SE (conservative for crossover)')
d,o=outcome('NCT01791972','<10%'); mm=measure(o)
print('  protected (<10% fall): albuterol',mm['OG000']['value'],'% vs placebo',mm['OG001']['value'],'%')
n=38; a=round(mm['OG000']['value']/100*n); b=round(mm['OG001']['value']/100*n)
print('  implied counts',a,b,'Fisher exact p',stats.fisher_exact([[a,n-a],[b,n-b]])[1])
add('NCT01791972','exercise','% protected (<10% fall FEV1)',design='randomized crossover, quadruple masked, n=38',effect=mm['OG000']['value']-mm['OG001']['value'],p=stats.fisher_exact([[a,n-a],[b,n-b]])[1],note='own Fisher exact from implied counts')
d,o=outcome('NCT01791972','>20%'); mm=measure(o)
a,b=int(mm['OG000']['value']),int(mm['OG001']['value'])
print('  unprotected (>20% fall):',a,'vs',b,'Fisher exact p',stats.fisher_exact([[a,n-a],[b,n-b]])[1])
add('NCT01791972','exercise','n unprotected (>20% fall FEV1)',design='randomized crossover, quadruple masked, n=38',effect=a-b,p=stats.fisher_exact([[a,n-a],[b,n-b]])[1],note='own Fisher exact')

# 2. Randomized placebo- and dose-controlled methacholine bronchoprovocation
d,o=outcome('NCT02584257','Post-dose PC20'); m=measure(o); disp=o.get('dispersionType')
print('\n== NCT02584257 methacholine challenge, LS mean log2(PC20),',disp)
labels={g['id']:g['title'] for g in o['groups']}
for g in ['OG001','OG002','OG003','OG004']:
    se1,_=se_from(m[g],disp); se2,_=se_from(m['OG000'],disp)
    r=contrast(f'{labels[g]} - placebo',g,'OG000',m[g],m['OG000'],se1,se2)
    fold=2**r['diff']
    print(f'    fold-shift in methacholine PC20 = {fold:.2f}x')
    add('NCT02584257','methacholine (muscarinic)','log2 PC20',design='randomized crossover, double masked, n=217',effect=r['diff'],se=r['se'],p=r['p'],ci=r['ci'],fold=fold,note='own z-test of posted LS means +/- SE; endpoint analyzed on log2(PC20) scale')
print('  trial-posted analyses:')
for x in o['analyses'][:4]: print('   ',x['groupIds'],x['paramValue'],x['ciLowerLimit'],x['ciUpperLimit'],x['pValue'])

# 3. Randomized placebo-controlled asthma bronchodilation (Ventolin 200 mcg)
for match,lab in [('AUC 0-6 Hours (mL) for Ventolin Evohaler Compared With Placebo','FEV1 AUC 0-6h (mL)'),('AUC 0-4 Hours (mL) for Ventolin Evohaler Compared With Placebo','FEV1 AUC 0-4h (mL)'),('Peak Change From Baseline in FEV1 (mL) for Ventolin Evohaler Compared With Placebo','peak FEV1 change (mL)')]:
    d,o=outcome('NCT06644924',match); m=measure(o); disp=o.get('dispersionType')
    print('\n== NCT06644924 asthma,',lab,',',disp)
    se1,_=se_from(m['OG000'],disp); se2,_=se_from(m['OG001'],disp)
    r=contrast('Ventolin - placebo','OG000','OG001',m['OG000'],m['OG001'],se1,se2)
    an=o['analyses'][0] if o.get('analyses') else {}
    print('   trial-posted analysis: diff',an.get('paramValue'),'95% CI',an.get('ciLowerLimit'),an.get('ciUpperLimit'),'p',an.get('pValue'))
    add('NCT06644924','baseline asthmatic bronchomotor tone',lab,design='randomized crossover, quadruple masked, n=118',effect=r['diff'],se=r['se'],p=r['p'],ci=r['ci'],note='own z-test from posted LS means and 95% CI widths (conservative for crossover)')

# 4. Ozone + exercise, salbutamol vs placebo; FVC change (litres)
d,o=outcome('NCT05087693','Change in FVC'); m=measure(o); disp=o.get('dispersionType')
print('\n== NCT05087693 ozone+exercise, change in FVC (litres),',disp)
for g,h,trig in [('OG000','OG002','ozone + exercise'),('OG001','OG003','filtered air + exercise')]:
    se1,_=se_from(m[g],disp); se2,_=se_from(m[h],disp)
    r=contrast(f'salbutamol - placebo ({trig})',g,h,m[g],m[h],se1,se2)
    add('NCT05087693',trig,'change in FVC (L)',design='randomized crossover, double masked, n=18',effect=r['diff'],se=r['se'],p=r['p'],ci=r['ci'],note='own z-test from posted means and 95% CI widths')

# 5. Reversal of an established methacholine spasm by albuterol, stratified by ADRB2 Arg16Gly
for match,visit in [('Bronchodilator Response to Methacholine (PC20) After Visit 2','visit2'),('Bronchodilator Response Following Methacholine Challenge at Visit 3','visit3'),('Bronchodilator Response Following Methacholine Challenge at Visit 4','visit4')]:
    d,o=outcome('NCT00708227',match); m=measure(o); disp=o.get('dispersionType')
    denoms={c['groupId']:c['value'] for dn in o.get('denoms',[]) for c in dn['counts']}
    print(f'\n== NCT00708227 {visit}: albuterol 2.5 mg reversal AUC after methacholine PC20, {disp}')
    for g in m:
        print('   ',{x['id']:x['title'] for x in o['groups']}[g],m[g]['value'],'+/- SD',m[g]['spread'],'n',denoms.get(g))
    # genotype contrast within ancestry: Arg16Arg vs Gly16Gly, visit 2
    if visit=='visit2':
        for a,b,ancestry in [('OG000','OG001','White'),('OG002','OG003','African American')]:
            na,nb=float(denoms[a]),float(denoms[b]); va,vb=m[a]['value'],m[b]['value']; sa,sb=m[a]['spread'],m[b]['spread']
            se=math.sqrt(sa**2/na+sb**2/nb); t=(va-vb)/se
            df=(sa**2/na+sb**2/nb)**2/((sa**2/na)**2/(na-1)+(sb**2/nb)**2/(nb-1))
            p=2*stats.t.sf(abs(t),df)
            print(f'   own Welch t {ancestry} Arg16Arg-Gly16Gly: diff {va-vb:.2f}, t {t:.2f}, df {df:.1f}, p {p:.3f}')
            add('NCT00708227','methacholine reversal, ADRB2 genotype',f'albuterol FEV1 AUC ({ancestry} Arg16Arg - Gly16Gly)',design='genotype-stratified, n=88',effect=va-vb,p=p,note='own Welch t from posted means/SD/n; no randomized drug comparator')
# posted ANOVA p-values for genotype vs methacholine sensitivity
d,o=outcome('NCT00708227','Log10 PC20 to Methacholine After Visit 2')
print('   posted ANOVA genotype p-values:',[x.get('pValue') for x in (o.get('analyses') or [])])

# 6. Genotype-stratified response to a beta2 agonist (salmeterol) on exercise challenge
d,o=outcome('NCT00595361','Comparison of the Maximum Percent Fall'); m=measure(o); denoms={c['groupId']:c['value'] for dn in o.get('denoms',[]) for c in dn['counts']}
na,nb=float(denoms['OG000']),float(denoms['OG001']); va,vb=m['OG000']['value'],m['OG001']['value']; sa,sb=m['OG000']['spread'],m['OG001']['spread']
se=math.sqrt(sa**2/na+sb**2/nb); t=(va-vb)/se
df=(sa**2/na+sb**2/nb)**2/((sa**2/na)**2/(na-1)+(sb**2/nb)**2/(nb-1)); p=2*stats.t.sf(abs(t),df)
print(f'\n== NCT00595361 Arg16Arg (n={na:.0f}) vs Gly16Gly (n={nb:.0f}): max % fall FEV1 {va} +/- {sa} vs {vb} +/- {sb}; diff {va-vb:.2f}, t {t:.2f}, df {df:.1f}, p {p:.3f}')
add('NCT00595361','exercise + ADRB2 genotype','max % fall FEV1 (Arg16Arg - Gly16Gly)',design='genotype-stratified, non-randomized, n=30',effect=va-vb,p=p,note='own Welch t; salmeterol (LABA), not salbutamol')

keys=['nct','trigger','endpoint','design','effect','se','p','ci','fold','note']
with open('tables/trial_results.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=keys); w.writeheader()
    for r in rows: w.writerow({k:r.get(k,'') for k in keys})
print('\nwrote tables/trial_results.csv with',len(rows),'own contrasts')

#!/usr/bin/env python3
"""Extract GSE7483 sample-level systolic BP metadata and test perturbation contrasts."""
import glob,re,json
import numpy as np
from scipy.stats import ttest_ind
from collections import defaultdict
titles=json.load(open('/app/analysis/GSE7483_sample_titles.json'))
def group(title):
    if 'SHR treated w/ nifedipine, biological' in title: return 'SHR_nifedipine'
    if 'washed out' in title: return 'SHR_wash'
    if 'WKY treated w/ angtiotensin' in title: return 'WKY_angiotensin'
    if 'SHR control' in title: return 'SHR_control'
    if 'WKY control' in title: return 'WKY_control'
def bpval(path):
    for line in open(path,errors='ignore'):
        m=re.search(r'mean systolic blood pressure = (\d+)\+/-(\d+)\s*mm\s*HG',line,re.I)
        if m: return int(m.group(1)),int(m.group(2))
    return None
def sample_channel(path):
    # ch1 is non-reference sample if title starts with cy5; ch2 otherwise
    title=next((l.split('=',1)[1].strip() for l in open(path,errors='ignore') if l.startswith('!Sample_title')),None)
    lines=open(path,errors='ignore').read().splitlines()
    ch=[l for l in lines if 'mean systolic blood pressure' in l]
    # first characteristic belongs to ch1 (Cy5), second to ch2 (Cy3)
    return title,ch
rows=[]
for p in sorted(glob.glob('/app/data/geo/brief/GSM*_brief.txt')):
    gsm=re.search(r'(GSM\d+)',p).group(1)
    title=titles[gsm]['title']; grp=group(title)
    lines=open(p,errors='ignore').read().splitlines()
    vals=[int(m.group(1)) for l in lines if (m:=re.search(r'mean systolic blood pressure = (\d+)\+/-(\d+)\s*mm\s*HG',l,re.I))]
    sds=[int(m.group(2)) for l in lines if (m:=re.search(r'mean systolic blood pressure = (\d+)\+/-(\d+)\s*mm\s*HG',l,re.I))]
    # the reference pool is WKY control with 107+/-8; choose the non-107 value for treated/control groups
    nonref=[(v,s) for v,s in zip(vals,sds) if v!=107]
    if len(nonref)==1: mean,sd=nonref[0]
    elif grp=='WKY_control': mean,sd=107,8
    else: mean,sd=(None,None)
    rows.append({'gsm':gsm,'group':grp,'title':title,'mean_sbp':mean,'sd_sbp':sd,'all_bp_fields':vals})
# one value per biological replicate, not per dye-flip array
bygroup=defaultdict(dict)
for r in rows:
    m=re.search(r'rep (\d+)([gr])',r['title'])
    if m: bygroup[r['group']][m.group(1)]=r
summary={}
for g,d in bygroup.items():
    vals=[x['mean_sbp'] for x in d.values() if x['mean_sbp']]; sds=[x['sd_sbp'] for x in d.values() if x['sd_sbp']]
    summary[g]={'n_replicates':len(vals),'mean_sbp':float(np.mean(vals)),'sample_sd':float(np.std(vals,ddof=1)) if len(vals)>1 else None,'reported_sd':float(np.mean(sds)),'values':vals,'reported_sds':sds}
def welch_from_summary(a,b):
    # approximate t-test from reported group means/SDs and biological replicate counts
    A,B=summary[a],summary[b]; na,nb=A['n_replicates'],B['n_replicates']
    # use reported SD (within-group animal SD) as group variance estimate
    va,vb=A['reported_sd']**2,B['reported_sd']**2
    if na==0 or nb==0 or not np.isfinite(va) or not np.isfinite(vb) or va==0 or vb==0: return {'contrast':f'{a} - {b}','error':'missing group data'}
    se=np.sqrt(va/na+vb/nb); diff=A['mean_sbp']-B['mean_sbp']
    df=(va/na+vb/nb)**2/((va/na)**2/(na-1)+(vb/nb)**2/(nb-1))
    from scipy.stats import t
    p=2*t.sf(abs(diff/se),df)
    return {'contrast':f'{a} - {b}','difference_mmHg':float(diff),'se':float(se),'df':float(df),'t':float(diff/se),'p':float(p),'cohens_d':float(diff/np.sqrt((va+vb)/2))}
contrasts=[welch_from_summary(a,b) for a,b in [('SHR_control','SHR_nifedipine'),('SHR_control','WKY_control'),('SHR_wash','SHR_nifedipine'),('WKY_angiotensin','WKY_control'),('SHR_control','SHR_wash')]]
out={'summary':summary,'contrasts':contrasts,'replicate_rows':rows}
print(json.dumps({'summary':summary,'contrasts':contrasts},indent=2))
json.dump(out,open('/app/analysis/geo_bp.json','w'),indent=2)

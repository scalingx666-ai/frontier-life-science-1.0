import csv, re, json
import numpy as np
from scipy.optimize import curve_fit
from scipy import stats

AID = '1963593'
h = None
rows = {}
with open(f'pubchem/AID{AID}.csv') as f:
    r = csv.reader(f); h = next(r)
    for row in r:
        rows.setdefault(row[2], []).append(row)

col = {}
for i,c in enumerate(h):
    m = re.match(r'(Ratio|W530|W460)-Activity at ([\d.eE+-]+) uM-Replicate_(\d+)$', c)
    if m: col.setdefault((m.group(1), int(m.group(3))), []).append((float(m.group(2)), i))

def hill(x, bottom, top, logec50, slope):
    return bottom + (top-bottom)/(1+10**((logec50-np.log10(x))*slope))

def fit_curve(cs, ys):
    cs, ys = np.array(cs), np.array(ys)
    p0 = [np.median(ys[:3]), np.median(ys[-3:]), np.log10(cs[len(cs)//2]), 1.0]
    bounds = ([-100, 0, -8, 0.2], [100, 250, 6, 6])
    try:
        p, _ = curve_fit(hill, cs, ys, p0=p0, bounds=bounds, maxfev=20000)
        pred = hill(cs, *p)
        r2 = 1 - np.sum((ys-pred)**2)/np.sum((ys-ys.mean())**2)
        return dict(bottom=p[0], top=p[1], ec50=10**p[2], slope=p[3], r2=r2, n=len(cs))
    except Exception as e:
        return dict(error=str(e))

# our own fits of every raw concentration-response curve for salbutamol and controls
out = {}
for cid, label in [('2083','salbutamol'), ('3779','isoprenaline (positive control)'), ('5561','control CID 5561')]:
    curves = []
    for row in rows.get(cid, []):
        for (ch, rep), pts in col.items():
            if ch != 'Ratio': continue
            cs, ys = [], []
            for c,i in pts:
                if row[i] != '': cs.append(c); ys.append(float(row[i]))
            if len(cs) >= 8:
                fit = fit_curve(cs, ys)
                fit.update(sid=row[1], rep=rep, ch=ch, depositor_potency=row[h.index(f'Potency-Replicate_{rep}')] if f'Potency-Replicate_{rep}' in h else None)
                curves.append(fit)
    out[label] = curves
    ecs = [c['ec50'] for c in curves if 'ec50' in c]
    print(f'== {label}: {len(curves)} raw curves fitted')
    for c in curves:
        print('  SID',c['sid'],'rep',c['rep'],'n',c['n'],'EC50(uM)',f"{c.get('ec50',float('nan')):.5f}",'Emax',f"{c.get('top',float('nan')):.1f}",'slope',f"{c.get('slope',float('nan')):.2f}",'R2',f"{c.get('r2',float('nan')):.3f}",'depositor',c['depositor_potency'])
    if ecs:
        print('  geometric mean EC50 (uM)',f'{np.exp(np.mean(np.log(ecs))):.5f}','range',f'{min(ecs):.5f}-{max(ecs):.5f}')

# rank of salbutamol among all compounds with a depositor potency in replicate 1
pot_idx = h.index('Potency-Replicate_1'); phen_idx = h.index('Phenotype-Replicate_1'); outc_idx = h.index('PUBCHEM_ACTIVITY_OUTCOME')
pots = []
for cid, rr in rows.items():
    for row in rr:
        if row[pot_idx] and row[phen_idx]=='Activator' and row[outc_idx]=='Active':
            try: pots.append((float(row[pot_idx]), cid, row[1]))
            except: pass
pots.sort()
sal = [p for p in pots if p[1]=='2083']
print('\n== rank among active activators with potency in replicate 1')
print('n active activators',len(pots),'salbutamol entries',sal)
for s in sal: print('  salbutamol potency',s[0],'uM; percentile',100*(1-pots.index(s)/len(pots)))
print('  median potency of active activators',np.median([p[0] for p in pots]))

# concise assay outcomes for salbutamol across the same-platform Tox21 panel
conc = {}
for a in [1963593,1963592,1963590,1963588,1963589,2060914,2060913,485366,2061098,2061107]:
    with open(f'pubchem/AID{a}_concise.csv') as f:
        rr = csv.DictReader(f)
        cc = [x for x in rr if x['CID']=='2083']
        hits = []
        for x in cc:
            hits.append({k:v for k,v in x.items() if v not in ('',None) and k in ('PUBCHEM_SID','PUBCHEM_ACTIVITY_OUTCOME','PUBCHEM_ACTIVITY_SCORE','Activity Value [uM]','Activity Name','Assay Name','Phenotype','Potency','Efficacy')})
        conc[a]=hits
        print(f'AID {a}: salbutamol rows = {len(cc)}', hits[:2])

json.dump({'fits':out,'panel':conc}, open('tables/tox21_results.json','w'), indent=1, default=str)

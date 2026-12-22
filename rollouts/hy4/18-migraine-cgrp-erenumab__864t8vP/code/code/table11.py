"""Reconstruct numeric Table 11 (cAMP IC50 and 125I-CGRP Ki) from OCR of patent figure images,
then analyse selectivity with internal receptor controls."""
import re, json, csv
import numpy as np
from scipy.stats import spearmanr, pearsonr
rows=[]; cur={}
for fn in ['table11a.png','table11b.png']:
    for line in open('/app/analysis/results/ocr_table11.txt'):
        m=re.match(r'^=== (\S+)',line)
        if m:
            active=(m.group(1)==fn); continue
        if not active: continue
        m=re.match(r'^(\d+) (\d+) (.+) ([0-9.]+)$',line.strip())
        if not m: continue
        x,y,txt,score=int(m.group(1)),int(m.group(2)),m.group(3),float(m.group(4))
        txt=eval(txt) if txt.startswith(("'",'"')) else txt
        rows.append((fn,x,y,txt))
# cluster by y within each image
out=[]
for fn in ['table11a.png','table11b.png']:
    rr=[r for r in rows if r[0]==fn and r[1]<300000]
    rr.sort(key=lambda r:r[2])
    groups=[]
    for r in rr:
        if groups and abs(groups[-1][0][2]-r[2])<25: groups[-1].append(r)
        else: groups.append([r])
    for g in groups:
        g.sort(key=lambda r:r[1])
        cells=[r[3] for r in g]
        if cells and re.match(r'^\d\d[A-Z0-9]+\.\d',cells[0]): out.append(cells)
print('n reconstructed clone rows',len(out))
cols=['clone','hCGRPR_IC50_nM','cyno_IC50_nM','rat_IC50_nM','hAmylin_IC50_nM','hAM1_IC50_nM','hAM2_IC50_nM','Ki_nM']
clean=[]
for c in out:
    # keep numeric cells only (OCR may split header fragments); expect 8 cells
    v=[x for x in c if re.match(r'^[0-9]|^\>1000$|^\d\d[A-Z0-9]+\.\d',x)]
    if len(v)>=8: clean.append(v[:8])
    else: print('SKIP',c)
print('n complete rows',len(clean))
with open('/app/analysis/results/table11.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow(cols); w.writerows(clean)
def num(s): return 1000.0 if s.startswith('>') else float(s)
import pandas as pd
d=pd.DataFrame(clean,columns=cols)
for c in cols[1:]: d[c]=d[c].map(num)
print(d.to_string(index=False))
print('=== summary')
print('n clones',len(d))
print('hCGRPR IC50 median',d.hCGRPR_IC50_nM.median(),'range',d.hCGRPR_IC50_nM.min(),d.hCGRPR_IC50_nM.max())
print('Ki median',d.Ki_nM.median(),'range',d.Ki_nM.min(),d.Ki_nM.max())
print('all control receptors >1000 nM:',bool((d[['rat_IC50_nM','hAmylin_IC50_nM','hAM1_IC50_nM','hAM2_IC50_nM']]>=1000).all().all()))
print('min selectivity ratio (control/hCGRPR) across all clones:',1000/d.hCGRPR_IC50_nM.max())
e4=d[d.clone.str.contains('04E4')]
print('=== clone 04E4.2 (identity chain: AMG 334 = antibody 4E4)')
print(e4.to_string(index=False))
print('04E4.2 selectivity vs >1000 nM controls:',1000/float(e4.hCGRPR_IC50_nM.iloc[0]))
print('04E4.2 Ki/IC50:',float(e4.Ki_nM.iloc[0])/float(e4.hCGRPR_IC50_nM.iloc[0]))
rho,p=spearmanr(d.hCGRPR_IC50_nM,d.Ki_nM); print('Spearman IC50 vs Ki',rho,p)
rho2,p2=pearsonr(np.log10(d.hCGRPR_IC50_nM),np.log10(d.Ki_nM)); print('Pearson log IC50 vs log Ki',rho2,p2)
rho3,p3=pearsonr(np.log10(d.hCGRPR_IC50_nM),np.log10(d.cyno_IC50_nM)); print('Pearson human vs cyno log IC50',rho3,p3)
res={'n':len(d),'ic50_median':float(d.hCGRPR_IC50_nM.median()),'ki_median':float(d.Ki_nM.median()),
     'spearman_ic50_ki':[float(rho),float(p)],'pearson_log_ic50_ki':[float(rho2),float(p2)],
     'pearson_log_human_cyno':[float(rho3),float(p3)],'e4':e4.to_dict('records')[0]}
json.dump(res,open('/app/analysis/results/table11_stats.json','w'),indent=1)

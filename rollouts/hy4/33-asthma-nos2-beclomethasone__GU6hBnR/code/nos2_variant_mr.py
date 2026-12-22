import json,numpy as np
from scipy.stats import norm
rows=json.load(open('gwas_nos2_region_rows.json'))
variants=[
 {'rsid':'rs2297518','pos':27769571,'trait':'NOS2 protein levels','beta':-0.08527236,'ci':(0.069,0.101),'p':2e-25,'acc':'GCST90470063'},
 {'rsid':'rs2531870','pos':27818353,'trait':'exhaled nitric oxide','beta':0.1437,'ci':(0.12,0.17),'p':1e-29,'acc':'GCST90044843'},
 {'rsid':'rs944722','pos':27765011,'trait':'childhood exhaled nitric oxide','beta':-0.073,'ci':(0.049,0.097),'p':1e-09,'acc':'GCST002304'}]
out=[]
for v in variants:
 f=None
 f=next((a for a in rows if int(a[1])==v['pos']),None)
 if not f: print(v['rsid'],'no GWAS row'); continue
 orr=float(f[4]); p=float(f[7]); b=np.log(orr); z=norm.isf(p/2); se=abs(b)/z
 exp_se=(v['ci'][1]-v['ci'][0])/(2*1.96)
 wald=b/v['beta']; wald_se=np.sqrt((se/abs(v['beta']))**2+(b*exp_se/v['beta']**2)**2)
 print(v['rsid'],v['trait'],'exposure beta',v['beta'],'SE',exp_se,'p',v['p'],'| asthma OR',orr,'logOR',b,'p',p,'SE',se,'| Wald ratio',wald,'SE',wald_se,'z',wald/wald_se,'p',2*norm.sf(abs(wald/wald_se)))
 out.append({**v,'exposure_se':exp_se,'asthma_or':orr,'asthma_logor':b,'asthma_p':p,'asthma_se':se,'wald_ratio':wald,'wald_se':wald_se,'wald_p':2*norm.sf(abs(wald/wald_se))})
json.dump(out,open('nos2_variant_mr.json','w'),indent=1)

"""Own re-analysis of ClinicalTrials.gov results for NCT02630459 (phase 2, episodic migraine)."""
import json, numpy as np
from scipy.stats import norm, chi2
d=json.load(open('/app/analysis/data/NCT02630459.json'))
om=d['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
o=om[0]
means={}; ses={}
for c in o['classes']:
    for cat in c['categories']:
        for m in cat['measurements']:
            if m.get('value') is not None:
                means[m['groupId']]=float(m['value'])
                ses[m['groupId']]=abs(float(m['upperLimit'])-float(m['lowerLimit']))/(2*1.96)
print('LS means and derived SE',means,ses)
titles={g['id']:g['title'] for g in o['groups']}
doses={'OG000':0,'OG001':28,'OG002':70,'OG003':140}
y=np.array([means[k] for k in doses]); se=np.array([ses[k] for k in doses]); w=1/se**2
x=np.log10([1,28,70,140])  # placebo coded as 1 mg-equivalent for log scale
X=np.vstack([np.ones(4),x]).T
beta=np.linalg.solve(X.T@(w[:,None]*X),X.T@(w*y)); cov=np.linalg.inv(X.T@(w[:,None]*X))
z=beta[1]/np.sqrt(cov[1,1]); p=2*norm.sf(abs(z))
print('weighted log-dose trend slope',beta[1],'SE',np.sqrt(cov[1,1]),'z',z,'p',p)
# verify reported LS mean differences match group differences
an=[a['paramValue'] for a in o['analyses'][:3]]
pred=[means['OG003']-means['OG000'],means['OG002']-means['OG000'],means['OG001']-means['OG000']]
print('reported LS differences (140,70,28)',an,'recomputed from group LS means',[round(v,2) for v in pred])
# 50% responder common odds ratios
o2=om[2]; print('reported ORs (140,70,28)',[a['paramValue'] for a in o2['analyses'][:3]])
print('responder rates',{titles[g]:v for g,v in [(m['groupId'],m['value']) for c in o2['classes'] for cat in c['categories'] for m in cat['measurements']]})
print('enrollment',d['protocolSection']['designModule']['enrollmentInfo'])
json.dump({'means':means,'ses':ses,'trend_slope':float(beta[1]),'trend_p':float(p)},open('/app/analysis/results/trial_stats.json','w'),indent=1)

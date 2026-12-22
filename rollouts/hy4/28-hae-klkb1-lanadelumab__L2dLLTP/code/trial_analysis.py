"""Independent analysis of the randomized placebo-controlled DX-2930/lanadelumab trial."""
import json,numpy as np,pandas as pd
from scipy.stats import norm
D='/app/analysis/data'; T='/app/analysis/tables'
d=json.load(open(D+'/NCT02586805.json'))
p=d['protocolSection']; r=d['resultsSection']
print('trial',p['identificationModule']['nctId'],'phase',p['designModule']['phases'],'enrollment',p['designModule']['enrollmentInfo'],'masking',p['designModule']['designInfo']['maskingInfo'])
print('arms:'); [print(' ',a['label']) for a in p['armsInterventionsModule']['armGroups']]
om=r['outcomeMeasuresModule']['outcomeMeasures']
rows=[]
for o in om:
    if o.get('type')!='PRIMARY': continue
    lab={g['id']:g['title'] for g in o['groups']}
    meas={}
    for c in o['classes']:
        for cat in c['categories']:
            for m in cat['measurements']:
                meas[m['groupId']]=(float(m['value']),float(m['lowerLimit']),float(m['upperLimit']))
    print('\n',o['title'],'param',o.get('paramType'),o.get('dispersionType'))
    pv,l,u=meas['OG000']; sep=(np.log(u)-np.log(l))/(2*1.96)
    for gid in ['OG001','OG002','OG003']:
        v,lo,hi=meas[gid]; se=(np.log(hi)-np.log(lo))/(2*1.96)
        rr=v/pv; logrr=np.log(rr); s= np.sqrt(se**2+sep**2)
        ci=(np.exp(logrr-1.96*s),np.exp(logrr+1.96*s)); z=logrr/s; pval=2*norm.sf(abs(z))
        rows.append(dict(outcome=o['title'],arm=lab[gid],ls_mean=v,ci_low=lo,ci_high=hi,
                         placebo_ls_mean=pv,rate_ratio=rr,rr_ci_low=ci[0],rr_ci_high=ci[1],
                         pct_reduction=100*(1-rr),z=z,p_value=pval))
    for a in o.get('analyses',[]):
        print(' reported',a['groupIds'],a['paramType'],a['paramValue'],a['ciLowerLimit'],a['ciUpperLimit'],'p',a['pValue'])
df=pd.DataFrame(rows); df.to_csv(T+'/trial_primary_rates.tsv',sep='\t',index=False)
print('\n',df.to_string(index=False,float_format=lambda x:f'{x:.4g}'))
# baseline comparability (raw posted aggregate data)
bc=r['baselineCharacteristicsModule'].get('measures',[])
print('\nbaseline measures',len(bc))
for m in bc[:8]:
    print(' ',m.get('title'),m.get('units'),m.get('paramType'))
    for c in m.get('classes',[]):
        for cat in c.get('categories',[]):
            for v in cat.get('measurements',[]):
                print('   ',v['groupId'],v.get('value'),v.get('spread'),v.get('lowerLimit'),v.get('upperLimit'))
# adverse events overview
ae=r['adverseEventsModule']; print('\nAE freq threshold',ae.get('frequencyThreshold'),'groups',[g['id'] for g in ae.get('groups',[])])
print('serious AE counts (first 5):')
for g in ae.get('seriousNumAffected',[])[:5]: print(' ',g)

"""BRIM-3 ClinicalTrials.gov registry results: own analysis of raw outcome counts."""
import json, math
import numpy as np
from scipy import stats
d=json.load(open('/app/analysis/logs/ct_brim3.json'))
ps=d['protocolSection'];rs=d['resultsSection']
print('NCT',ps['identificationModule']['nctId'],ps['identificationModule']['briefTitle'])
print('enrolment',ps['designModule'].get('enrollmentInfo'),'phase',ps['designModule'].get('phases'))
crit=ps['eligibilityModule']['eligibilityCriteria']
print('V600E eligibility phrase present:', 'positive for BRAF V600E mutation' in crit)
print('arms:',[(g['id'],g['title']) for g in rs['outcomeMeasuresModule']['outcomeMeasures'][2]['groups']])

def table(i):
    o=rs['outcomeMeasuresModule']['outcomeMeasures'][i]
    cls={c.get('title','value'):[m['value'] for cat in c['categories'] for m in cat['measurements']] for c in o.get('classes',[])}
    den={c['groupId']:int(c['value']) for c in (o.get('denoms') or [{}])[0].get('counts',[])}
    return o,cls,den
def fisher2(a,n1,b,n2,label):
    t=[[a,n1-a],[b,n2-b]]
    OR,p=stats.fisher_exact(t)
    # exact CI via noncentral (fisher) is not in scipy; use log OR Woolf CI
    ln=np.log(OR);se=math.sqrt(1/a+1/(n1-a)+1/b+1/(n2-b))
    ci=(math.exp(ln-1.96*se),math.exp(ln+1.96*se))
    rd=a/n1-b/n2
    sed=math.sqrt(a*(n1-a)/n1**3+b*(n2-b)/n2**3)
    print(label,'counts',t,'rates',round(a/n1,3),round(b/n2,3),'OR',round(OR,2),
          '95%CI',np.round(ci,2),'Fisher p',f'{p:.3g}','risk diff',round(rd,3),
          '95%CI',np.round([rd-1.96*sed,rd+1.96*sed],3),'NNT',round(1/rd,2))
    return OR,p,rd
o,cls,den=table(2)
r=cls['Responders'];nr=cls['Non-responders']
print('BOR denominator',den,'full outcome time frame',o['timeFrame'])
OR,p,rd=fisher2(int(r[0]),int(r[0])+int(nr[0]),int(r[1]),int(r[1])+int(nr[1]),'ORR (RECIST CR/PR)')
o1,c1,d1=table(1)
ev=c1['Participants with events'];no=c1['Participants without events']
or2,p2,rd2=fisher2(int(ev[0]),int(ev[0])+int(no[0]),int(ev[1]),int(ev[1])+int(no[1]),'PFS events')
o0,c0,d0=table(0)
ev0=c0['Participants with events'];no0=c0['Participants without events']
or3,p3,rd3=fisher2(int(ev0[0]),int(ev0[0])+int(no0[0]),int(ev0[1]),int(ev0[1])+int(no0[1]),'OS events')
for i in [3,4]:
    oi,_,_=table(i);print(oi['title'],'param',oi.get('paramType'),
       [(c.get('title','value'),[(m['groupId'],m['value'],m.get('lowerLimit'),m.get('upperLimit')) for cat in c['categories'] for m in cat['measurements']]) for c in oi.get('classes',[])])
# baseline balance controls
b=rs['baselineCharacteristicsModule']
groups={g['id']:g['title'] for g in b['groups']}
print('\nBASELINE',groups)
for m in b['measures']:
    cls=m.get('classes',[])
    if len(cls)==2 and all(len(c['categories'])==1 for c in cls):
        v={c['title']:[x['value'] for x in c['categories'][0]['measurements']] for c in cls}
        a=list(v.values())[0];bb=list(v.values())[1]
        try:
            t=[[int(a[0]),int(bb[0])],[int(a[1]),int(bb[1])]]
            print(' ',m['title'],'table',t,'Fisher p',f'{stats.fisher_exact(t)[1]:.3g}')
        except Exception: pass
# adverse events (serious/other) as safety context
ae=rs['adverseEventsModule']
print('\nAE frequency threshold',ae['frequencyThreshold'],'n serious event groups',len(ae['seriousEvents']),'other events',len(ae['otherEvents']))
json.dump({'nct':ps['identificationModule']['nctId'],'v600e_eligibility':'positive for BRAF V600E mutation' in crit,
 'orr':{'vem':int(r[0]),'n_vem':int(r[0])+int(nr[0]),'dtc':int(r[1]),'n_dtc':int(r[1])+int(nr[1]),'OR':OR,'p':p,'rd':rd},
 'pfs_events':{'vem':int(ev[0]),'n_vem':int(ev[0])+int(no[0]),'dtc':int(ev[1]),'n_dtc':int(ev[1])+int(no[1]),'OR':or2,'p':p2},
 'os_events':{'vem':int(ev0[0]),'n_vem':int(ev0[0])+int(no0[0]),'dtc':int(ev0[1]),'n_dtc':int(ev0[1])+int(no0[1]),'OR':or3,'p':p3}},
 open('/app/analysis/tables/clinical_results.json','w'),indent=1)

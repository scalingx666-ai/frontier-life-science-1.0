import json,numpy as np
from scipy.stats import chi2_contingency
j=json.load(open('/app/analysis/data/NCT03036124.json'))
flow=j['resultsSection']['participantFlowModule']['periods'][0]['milestones'][0]['achievements']
n={x['groupId']:int(x['numSubjects']) for x in flow}
o=j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
def count(i):return {x['groupId']:int(x['value']) for x in o[i]['classes'][0]['categories'][0]['measurements']}
e=count(0);a=count(4);n1,n0=n['FG000'],n['FG001'];e1,e0=e['OG000'],e['OG001']
r1,r0=e1/n1,e0/n0;rr=r1/r0;selog=np.sqrt(1/e1-1/n1+1/e0-1/n0);ci=np.exp(np.log(rr)+np.array([-1.96,1.96])*selog)
chi,p,dof,exp=chi2_contingency([[e1,n1-e1],[e0,n0-e0]],correction=False)
print('randomized',n1,n0,'primary events',e1,e0,'risks',r1,r0,'RR',rr,'95CI',ci,'chi2 p',p,'ARR',r0-r1,'NNT',1/(r0-r1))
print('registry HR',o[0]['analyses'][0]['paramValue'],o[0]['analyses'][0]['ciLowerLimit'],o[0]['analyses'][0]['ciUpperLimit'])
print('renal composite events',a,'HR',o[4]['analyses'][0]['paramValue'],'p',o[4]['analyses'][0]['pValue'])
print('all-cause mortality HR',o[5]['analyses'][0]['paramValue'],'p',o[5]['analyses'][0]['pValue'])

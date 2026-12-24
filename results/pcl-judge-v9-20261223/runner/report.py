from batch import *
from collections import Counter
from statistics import mean
sys.path.insert(0,str(root/'results'))
from verify_v9 import reward,freehand_judge as fj
def outcome(x):
 return 'strict' if int(x['strict']) else 'refuted' if int(x['calibrated_negative_success']) else 'partial' if int(x['positive_success']) else 'open' if int(x['calibrated_open_success']) else 'neither'
def export(name,data):
 if not data:return
 path=base/(name+'.csv')
 with path.with_suffix('.tmp').open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=data[0].keys());w.writeheader();w.writerows(data)
 path.with_suffix('.tmp').replace(path)
def verify(j,x):
 d=dest(j,x)
 marker=json.loads((d/'done.json').read_bytes())
 assert marker['trial']==x['trial'] and marker['judge']==models[j]
 out=d/marker['attempt']
 v=json.loads((out/'verifier/score_breakdown.json').read_bytes())
 q=v['judge'];skip=bool(q.get('skipped'));a=q.get('evidence_audit')
 assert skip==(x['critical_failed']=='True') and v['model']==models[j] and v['judge_reference_sha256']==x['reference_sha256']
 app=base/'inputs'/x['agent']/x['task'][:2]
 if not skip:
  assert q['protocol_version']=='v9' and q['blinded'] and q['reference_sha256']==x['reference_sha256']
  raw=fj.normalize(json.loads((out/'VERDICT.json').read_bytes()))
  for k,val in fj._aggregate([raw]).items():assert q[k]==val,k
  assert fj._evidence_audit(app,q)==a
 fired=[k for k,r in q['hard_gates'].items() if r['triggered']]
 z=reward.compute(x['task'],q['dimensions'],q.get('verdicts',{}),v['gates'],v['gate_metrics'],fired,skip,skip,evidence_audit=a)
 assert z==v['reward_details'] and z['reward']==marker['reward']==json.loads((out/'verifier/reward.json').read_bytes())['reward']
 full=v['full_chain_verdict']
 rec=dict(judge=j,model=models[j],agent=x['agent'],task=x['task'],trial=x['trial'],reward=z['reward'],strict=int(z['positive_success'] and full=='supported'),positive_success=z['positive_success'],calibrated_negative_success=z['calibrated_negative_success'],calibrated_open_success=z['calibrated_open_success'],full_chain_verdict=full,hard_gates='|'.join(fired),critical=skip,reference_sha256=x['reference_sha256'],coverage=(a or {}).get('coverage',''),record=str(out.relative_to(base)))
 for key in fj.DIM_KEYS:rec[key]=q['dimensions'].get(key,{}).get('score','')
 rec['outcome']=outcome(rec)
 return rec
def main():
 scores=[];pairs=[];summary=[]
 for x in rows():
  group={}
  for j in models:
   if (dest(j,x)/'done.json').exists():
    group[j]=verify(j,x);scores.append(group[j])
  if len(group)==2:
   y=dict(agent=x['agent'],task=x['task'],trial=x['trial'])
   for j,r in dict(**group,deepseek=x).items():
    y[j+'_reward']=float(r['reward']);y[j+'_outcome']=outcome(r);y[j+'_verdict']=r['full_chain_verdict']
   y['difference']=round(y['kimi_reward']-y['glm_reward'],4)
   pairs.append(y)
 for j in [*models,'deepseek']:
  pool=rows() if j=='deepseek' else [x for x in scores if x['judge']==j]
  for agent in sorted(set(x['agent'] for x in pool)):
   group=[x for x in pool if x['agent']==agent]
   c=Counter(map(outcome,group))
   summary.append(dict(judge=j,agent=agent,n=len(group),mean=round(mean(float(x['reward']) for x in group),6),**{k:c[k] for k in ['strict','partial','open','refuted','neither']}))
 export('scores',scores);export('comparison',pairs);export('leaderboard',sorted(summary,key=lambda x:(x['judge'],-x['strict'],-x['mean'])))
 print('verified',len(scores),'pairs',len(pairs),Counter(x['judge'] for x in scores))
 if len(pairs)==330:
  for key in ['outcome','verdict']:
   print(key,sum(y['kimi_'+key]==y['glm_'+key] for y in pairs))
  for j in models:
   pool=[x for x in scores if x['judge']==j]
   print(j,mean(x['reward'] for x in pool),Counter(map(outcome,pool)))
if __name__=='__main__':main()

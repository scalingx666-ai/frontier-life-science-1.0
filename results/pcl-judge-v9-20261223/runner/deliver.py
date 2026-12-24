from report import *
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
def read(name):
 return list(csv.DictReader((base/(name+'.csv')).open(encoding='utf-8-sig')))
scores=read('scores');pairs=read('comparison');table=read('leaderboard')
assert len(scores)==660 and len(pairs)==330 and len(table)==30 and all(int(r['n'])==33 for r in table)
assert len({(r['judge'],r['agent'],r['task']) for r in scores})==660
for j in models:
 group=[r for r in scores if r['judge']==j]
 print(j,Counter(r['hard_gates'] for r in group),Counter(r['critical'] for r in group))
 with (base/(j+'.jsonl')).open('w',encoding='utf8') as f:
  for r in group:
   path=base/r['record']
   b=json.loads((path/'verifier/score_breakdown.json').read_bytes())
   raw=json.loads((path/'VERDICT.json').read_bytes()) if r['critical']=='False' else None
   print(json.dumps(dict(agent=r['agent'],task=r['task'],trial=r['trial'],judge_model=models[j],commit=sha,strict=int(r['strict']),outcome=r['outcome'],reward=b['reward'],raw_verdict=raw,breakdown=b),ensure_ascii=False),file=f)
for a,b in [('kimi','glm'),('kimi','deepseek'),('glm','deepseek')]:
 print(a,b,[(key,sum(r[a+'_'+key]==r[b+'_'+key] for r in pairs)) for key in ['outcome','verdict']],sum((r[a+'_outcome']=='strict')==(r[b+'_outcome']=='strict') for r in pairs),mean(abs(float(r[a+'_reward'])-float(r[b+'_reward'])) for r in pairs))
export('disagreements',sorted([r for r in pairs if r['kimi_outcome']!=r['glm_outcome'] or r['kimi_verdict']!=r['glm_verdict']], key=lambda r:-abs(float(r['difference']))))
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':11})
fig,axes=plt.subplots(1,2,figsize=(17,7.6))
fig.subplots_adjust(left=.175,right=.946,bottom=.14,top=.78,wspace=.73)
fig.text(.035,.91,'Frontier Life Science 1.0   /   V9',size=23,weight='bold',color='#14283b')
fig.text(.035,.855,'Strict full-chain closures out of 33 tasks per agent     •     Mean reward shown at right     •     Same 330 submissions per judge',size=13,color='#45596d')
for ax,j,color in zip(axes,models,['#147f7b','#405eb3']):
 group=[r for r in table if r['judge']==j]
 ax.set_title('PCL   /   '+models[j],loc='left',size=15,color=color,weight='bold',pad=15)
 ax.text(1.02,1.035,'MEAN',transform=ax.transAxes,fontsize=10,color='#536478')
 ax.set_xlim(0,25);ax.set_ylim(9.6,-.6)
 ax.set_yticks(range(10),[r['agent'] for r in group])
 ax.set_xticks(range(0,26,5));ax.set_axisbelow(True);ax.grid(axis='x',color='#dce4e8')
 ax.tick_params(length=0,pad=7,colors='#233749')
 for sp in ax.spines.values():sp.set_visible(False)
 for i,r in enumerate(group):
  n=int(r['strict']);ax.barh(i,n,height=.61,color=color)
  ax.text(n+.35,i,str(n),va='center',weight='bold',color=color)
  ax.text(25.5,i,format(float(r['mean']),'.3f'),va='center',color='#233749')
fig.text(.035,.038,'Commit 0963c5f    /    Official V9 verifier    /    FreeHand 0.1.5    /    One sample per judged submission    /    Missing reports included as zeros',color='#536478')
fig.savefig(base/'leaderboard.png',dpi=165)
fig.savefig(base/'leaderboard.pdf')

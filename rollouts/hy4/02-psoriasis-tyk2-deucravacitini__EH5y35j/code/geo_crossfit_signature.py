import pandas as pd, numpy as np, json, itertools
from scipy import stats
norm=pd.read_csv('/app/data/GSE216458_IL23R_normalized_count_matrix.csv.gz',index_col=0)
raw=pd.read_csv('/app/data/GSE216458_IL23R_rawcount_matrix.csv.gz',index_col=0)
meta=pd.read_csv('/app/analysis/GSE216458_samples.tsv',sep='\t'); meta['key']=[x.strip().replace('\xa0','').strip() for x in meta.description]
key2g=dict(zip(meta.key,meta.genotype)); key2t=dict(zip(meta.key,meta.treatment))
suffixes=['IL1b_2_5ng_ml_IL23_100ng_ml','IL1b_2_5ng_ml','IL12_50ng_ml','IL23_100ng_ml','Unstimulated']
def donor(c):
 base=c.rsplit('_S',1)[0]
 for s in suffixes:
  if base.endswith(s): return base[:-len(s)].rstrip('_')
col2d={c:donor(c) for c in norm.columns}; keep=(raw>=10).sum(axis=1)>=10
norm=norm.loc[keep]
def col(d,t):
 return next(c for c in norm.columns if key2t[c].rstrip('_')==t.rstrip('_') and col2d[c]==d)
contrasts={'IL23_sensitized':('IL1b_2_5ng_ml_IL23_100ng_ml','IL1b_2_5ng_ml'),'IL23_direct':('IL23_100ng_ml','Unstimulated'),'IL12':('IL12_50ng_ml','Unstimulated'),'IL1b':('IL1b_2_5ng_ml','Unstimulated')}
WT=sorted({col2d[c] for c in norm.columns if key2g[c]=='WT/WT'})
P=['TYK2_P1104A_1','TYK2_P1104A_2']; others=['TYK2','IL23R_R381Q_1','IL23R_R381Q_2','IL12RB1']
pool=WT+P
def bh(p):
 p=np.asarray(p); order=np.argsort(p); q=np.empty_like(p); q[order]=np.minimum.accumulate((p[order]*len(p)/(np.arange(len(p))+1))[::-1])[::-1]; return np.minimum(q,1)
def select(D,alpha=.05,thresh=.3):
 m=D.mean(axis=0); sd=D.std(axis=0,ddof=1); t=m/(sd/np.sqrt(len(D))+1e-9); p=2*stats.t.sf(np.abs(t),df=len(D)-1); q=bh(p)
 sel=(q<alpha)&(m>thresh); return np.where(sel)[0],m,t,q
results={}
for name,(stim,base) in contrasts.items():
 R=pd.DataFrame({d:norm[col(d,stim)]-norm[col(d,base)] for d in pool+others}).T
 sel,m,t,q=select(R.loc[WT].values)
 print('\n',name,'WT-selected genes',len(sel),'mean WT log2FC of selected',round(float(m[sel].mean()),3),'max abs t',round(float(np.nanmax(np.abs(t))),2))
 print('top genes',list(R.columns[sel[np.argsort(t[sel])[-10:][::-1]]]))
 D=R.values; idx={d:i for i,d in enumerate(R.index)}
 def score(learner,subject):
  ls=np.array([idx[x] for x in learner]); sig=np.where(select(D[ls])[0])[0]; return D[idx[subject],sig].mean() if len(sig) else np.nan
 # cross-fitted scores for a given mutant pair and WT complement
 def run(pair):
  w=[d for d in pool if d not in pair]
  ws=[score([x for x in w if x!=d],d) for d in w]
  ps=[score(w,d) for d in pair]
  return np.mean(ps)-np.mean(ws),np.mean(ws),np.mean(ps),ws,ps
 obs,wm,pm,ws,ps=run(P)
 stats_perm=np.array([run(pair)[0] for pair in itertools.combinations(pool,2)])
 pval=np.mean(np.abs(stats_perm)>=abs(obs)-1e-12)
 # positive/negative control donor scores against full WT signature
 sig=select(R.loc[WT].values)[0]
 ctrls={d:float(R.loc[d].values[sig].mean()) if len(sig) else np.nan for d in others}
 results[name]={'selected_genes':len(sel),'WT_mean_score':wm,'P1104A_mean_score':pm,'difference':obs,'exact_perm_p':pval,'WT_scores':{d:float(x) for d,x in zip(WT,ws)},'P_scores':{d:float(x) for d,x in zip(P,ps)},'control_scores':ctrls,'top_genes':list(R.columns[sel[np.argsort(t[sel])[-10:][::-1]]])}
 print('crossfit WT mean %.3f P1104A mean %.3f diff %.3f exact permutation p %.4f'%(wm,pm,obs,pval))
 print('WT scores',{d:round(x,3) for d,x in zip(WT,ws)},'P',{d:round(x,3) for d,x in zip(P,ps)})
 print('control scores',{d:round(v,3) for d,v in ctrls.items()})
json.dump(results,open('/app/analysis/geo_crossfit_results.json','w'),indent=1)

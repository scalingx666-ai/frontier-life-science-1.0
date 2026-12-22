import pandas as pd, numpy as np, json, itertools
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
norm=norm.loc[keep]; raw=raw.loc[keep]
def col(d,t): return next(c for c in norm.columns if key2t[c].rstrip('_')==t.rstrip('_') and col2d[c]==d)
contrasts={'IL23_sensitized':('IL1b_2_5ng_ml_IL23_100ng_ml','IL1b_2_5ng_ml'),'IL23_direct':('IL23_100ng_ml','Unstimulated'),'IL12':('IL12_50ng_ml','Unstimulated'),'IL1b':('IL1b_2_5ng_ml','Unstimulated')}
WT=sorted({col2d[c] for c in norm.columns if key2g[c]=='WT/WT'}); P=['TYK2_P1104A_1','TYK2_P1104A_2']; others=['TYK2','IL23R_R381Q_1','IL23R_R381Q_2','IL12RB1']; pool=WT+P
out={}
for name,(stim,base) in contrasts.items():
 R=pd.DataFrame({d:norm[col(d,stim)]-norm[col(d,base)] for d in pool+others}).T
 D=R.values; idx={d:i for i,d in enumerate(R.index)}
 def run(pair,K):
  w=[d for d in pool if d not in pair]
  wi=[idx[x] for x in w]
  sig=np.argsort(D[wi].mean(axis=0))[-K:]
  ws=[D[idx[d]][np.argsort(D[[idx[x] for x in w if x!=d]].mean(axis=0))[-K:]].mean() for d in w]
  ps=[D[idx[d],sig].mean() for d in pair]
  return np.mean(ps)-np.mean(ws),np.mean(ws),np.mean(ps),ws,ps
 print('\n',name)
 for K in [50,100,200,500]:
  obs,wm,pm,ws,ps=run(P,K)
  st=np.array([run(pair,K)[0] for pair in itertools.combinations(pool,2)])
  pval=np.mean(np.abs(st)>=abs(obs)-1e-12)
  sig=np.argsort(R.loc[WT].values.mean(axis=0))[-K:]
  ctr={d:float(R.loc[d].values[sig].mean()) for d in others}
  out[f'{name}_K{K}']={'K':K,'WT_mean':wm,'P_mean':pm,'diff':obs,'perm_p':pval,'WT_scores':{d:float(x) for d,x in zip(WT,ws)},'P_scores':{d:float(x) for d,x in zip(P,ps)},'controls':ctr,'top_genes':list(R.columns[sig[-10:][::-1]])}
  print('K',K,'WT',round(wm,3),'P',round(pm,3),'diff',round(obs,3),'perm_p',round(pval,4),'controls',{d:round(v,3) for d,v in ctr.items()},'top',list(R.columns[sig[-5:][::-1]]))
json.dump(out,open('/app/analysis/geo_topk_perm_results.json','w'),indent=1)

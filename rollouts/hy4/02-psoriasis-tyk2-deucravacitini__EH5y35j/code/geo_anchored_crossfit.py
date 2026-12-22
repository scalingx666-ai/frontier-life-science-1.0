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
col2d={c:donor(c) for c in norm.columns}; keep=(raw>=10).sum(axis=1)>=10; norm=norm.loc[keep]
def col(d,t): return next(c for c in norm.columns if key2t[c].rstrip('_')==t.rstrip('_') and col2d[c]==d)
contrasts={'IL23_sensitized':('IL1b_2_5ng_ml_IL23_100ng_ml','IL1b_2_5ng_ml'),'IL23_direct':('IL23_100ng_ml','Unstimulated'),'IL12':('IL12_50ng_ml','Unstimulated'),'IL1b':('IL1b_2_5ng_ml','Unstimulated')}
WT=sorted({col2d[c] for c in norm.columns if key2g[c]=='WT/WT'}); P=['TYK2_P1104A_1','TYK2_P1104A_2']; anchor='TYK2'; pool=WT+P
def sig(D,wi,anchor_i,K):
 score=D[wi].mean(axis=0)-D[anchor_i]; cand=np.where(D[wi].mean(axis=0)>0.2)[0]
 return cand[np.argsort(score[cand])[-K:]]
out={}
for name,(stim,base) in contrasts.items():
 R=pd.DataFrame({d:norm[col(d,stim)]-norm[col(d,base)] for d in pool+[anchor,'IL23R_R381Q_1','IL23R_R381Q_2','IL12RB1']}).T
 D=R.values; idx={d:i for i,d in enumerate(R.index)}; ai=idx[anchor]
 def run(pair,K):
  w=[d for d in pool if d not in pair]; wi=np.array([idx[x] for x in w])
  ws=[]
  for d in w:
   lw=np.array([idx[x] for x in w if x!=d]); s=sig(D,lw,ai,K); ws.append(D[idx[d],s].mean())
  s=sig(D,wi,ai,K); ps=[D[idx[d],s].mean() for d in pair]
  return np.mean(ps)-np.mean(ws),np.mean(ws),np.mean(ps),ws,ps,R.columns[s]
 print('\n',name)
 for K in [10,20,50,100]:
  obs,wm,pm,ws,ps,genes=run(P,K)
  st=np.array([run(pair,K)[0] for pair in itertools.combinations(pool,2)])
  pval=np.mean(np.abs(st)>=abs(obs)-1e-12)
  out[f'{name}_K{K}']={'K':K,'WT_mean':wm,'P_mean':pm,'diff':obs,'perm_p':pval,'WT_scores':{d:float(x) for d,x in zip(WT,ws)},'P_scores':{d:float(x) for d,x in zip(P,ps)},'signature':list(genes)}
  print('K',K,'WT',round(wm,3),'P',round(pm,3),'diff',round(obs,3),'perm_p',round(pval,4),'genes',list(genes[-8:]))
json.dump(out,open('/app/analysis/geo_anchored_crossfit_results.json','w'),indent=1)

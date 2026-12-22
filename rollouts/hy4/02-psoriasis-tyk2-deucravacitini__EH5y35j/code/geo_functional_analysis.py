import pandas as pd, numpy as np, json, itertools
from scipy import stats
raw=pd.read_csv('/app/data/GSE216458_IL23R_rawcount_matrix.csv.gz',index_col=0)
meta=pd.read_csv('/app/analysis/GSE216458_samples.tsv',sep='\t')
meta['key']=[x.strip().replace('\xa0','').strip() for x in meta.description]
key2g=dict(zip(meta.key,meta.genotype)); key2t=dict(zip(meta.key,meta.treatment))
suffixes=['IL1b_2_5ng_ml_IL23_100ng_ml','IL1b_2_5ng_ml','IL12_50ng_ml','IL23_100ng_ml','Unstimulated']
def donor(c):
 base=c.rsplit('_S',1)[0]
 for s in suffixes:
  if base.endswith(s): return base[:-len(s)].rstrip('_')
 return base
col2d={c:donor(c) for c in raw.columns}
# library-size normalized log2 counts
cpm=raw/raw.sum(axis=0)*1e6
log=np.log2(cpm+1)
keep=(raw>=10).sum(axis=1)>=10
log=log.loc[keep]
print('genes retained',len(log),'donors',len(set(col2d.values())))
def col(d,t):
 same_t=[c for c in raw.columns if key2t[c].rstrip('_')==t.rstrip('_')]
 return next(c for c in same_t if col2d[c]==d)
contrasts={'IL23_sensitized':('IL1b_2_5ng_ml_IL23_100ng_ml','IL1b_2_5ng_ml'),
           'IL23_direct':('IL23_100ng_ml','Unstimulated'),
           'IL12':('IL12_50ng_ml','Unstimulated'),
           'IL1b':('IL1b_2_5ng_ml','Unstimulated')}
groups={'WT':sorted({col2d[c] for c in raw.columns if key2g[c]=='WT/WT'}),
        'P1104A':['TYK2_P1104A_1','TYK2_P1104A_2'],
        'TYK2_null':['TYK2'], 'IL23R_R381Q':['IL23R_R381Q_1','IL23R_R381Q_2'], 'IL12RB1_null':['IL12RB1']}
resp={}
for name,(stim,base) in contrasts.items():
 R={}
 for g,ds in groups.items():
  for d in ds: R[d]=log[col(d,stim)]-log[col(d,base)]
 resp[name]=pd.DataFrame(R).T
 print('\n',name,'mean absolute paired response by group',{g:round(resp[name].loc[ds].abs().mean().mean(),3) for g,ds in groups.items()})
# Cross-fitted projection onto WT cytokine-response signature
def centered_slope(y,x):
 yc=y-y.mean(); xc=x-x.mean(); return float(np.dot(yc,xc)/np.dot(xc,xc))
out={}
for name,R in resp.items():
 W=R.loc[groups['WT']].values; sig=W.mean(axis=0); denom=np.dot(sig-sig.mean(),sig-sig.mean())
 slopes={}
 for d in groups['WT']:
  loo=np.delete(W,groups['WT'].index(d),axis=0).mean(axis=0); slopes[d]=centered_slope(R.loc[d].values,loo)
 for g in ['P1104A','TYK2_null','IL23R_R381Q','IL12RB1_null']:
  for d in groups[g]: slopes[d]=centered_slope(R.loc[d].values,sig)
 wt=np.array([slopes[d] for d in groups['WT']]); p=np.array([slopes[d] for d in groups['P1104A']])
 allv=np.array(list(slopes.values())); labels=['P']*2+['W']*9
 diffs=[]
 for pair in itertools.combinations(range(11),2):
  pv=allv[list(pair)]; wv=np.delete(allv,list(pair)); diffs.append(pv.mean()-wv.mean())
 obs=p.mean()-wt.mean(); diffs=np.abs(np.array(diffs)); pval=(np.sum(diffs>=abs(obs)-1e-12))/len(diffs)
 # magnitude ratio on genes induced in WT, leave-one-out for WT and all-WT for others
 top=np.argsort(sig)[-200:]
 mags={}
 for d in groups['WT']:
  loo=np.delete(W,groups['WT'].index(d),axis=0).mean(axis=0)[top]; mags[d]=float(R.loc[d].values[top].mean())
 for g in ['P1104A','TYK2_null','IL23R_R381Q','IL12RB1_null']:
  for d in groups[g]: mags[d]=float(R.loc[d].values[top].mean())
 out[name]={'slopes':slopes,'WT_mean_slope':float(wt.mean()),'P1104A_mean_slope':float(p.mean()),'exact_permutation_p_two_sided':pval,'top200_induction':mags,'WT_mean_top200':float(np.mean([mags[d] for d in groups['WT']])),'P1104A_mean_top200':float(np.mean([mags[d] for d in groups['P1104A']]))}
 print('\nCONTRAST',name,'WT slope',round(wt.mean(),3),'P1104A slope',round(p.mean(),3),'exact p',pval)
 print('slopes',{k:round(v,3) for k,v in slopes.items()})
 print('top200 induction',{k:round(v,3) for k,v in mags.items()})
json.dump(out,open('/app/analysis/geo_functional_results.json','w'),indent=1)

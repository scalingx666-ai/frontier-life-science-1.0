import pandas as pd,numpy as np,re,scipy.stats as st,json
from statsmodels.formula.api import ols
# metadata
soft=open('/app/analysis/logs/GSE146104_family.soft').read().splitlines()
title={}
for l in soft:
 if l.startswith('!Sample_title'):
  sid,desc=l.split(' = ',1)[1].split(': ',1); title[sid]=desc
def group(desc):
 d=desc.lower(); geno='KO' if 'tyk2' in d and 'ko' in d else 'WT'
 if 'mock' in d: treat='mock'
 elif 'ifnl' in d: treat='IFNL_3' if '3 ng' in d else 'IFNL_low'
 elif 'ifnab' in d or 'ifnabd' in d: treat='IFNAB_3' if '3 ng' in d else 'IFNAB_low'
 else: treat='other'
 return geno,treat
grp={s:group(d) for s,d in title.items()}
# load matrices
def load(path,cols):
 df=pd.read_csv(path,sep='\t',index_col=0)
 df.columns=[c.strip("'") for c in df.columns]
 return np.log2(df[cols]+1)
aec=load('/app/data/raw/GSE146102_AEC.txt.gz',[k for k in title if k in pd.read_csv('/app/data/raw/GSE146102_AEC.txt.gz',sep='\t',nrows=0).columns.str.strip("'")])
nph=load('/app/data/raw/GSE146103_NPh.txt.gz',[k for k in title if k in pd.read_csv('/app/data/raw/GSE146103_NPh.txt.gz',sep='\t',nrows=0).columns.str.strip("'")])
print('AEC',aec.shape,'NPh',nph.shape)
sym={}
for l in open('/app/analysis/tables/ensembl_mouse_gene_symbols.tsv'):
 a,b=l.rstrip('\n').split('\t'); sym[a]=b
# group means
def means(df):
 return pd.DataFrame({f'{g}_{t}':df.loc[:,[s for s in df.columns if grp[s]==(g,t)]].mean(axis=1) for g in ['WT','KO'] for t in ['mock','IFNAB_low','IFNAB_3','IFNL_low','IFNL_3']})
A=means(aec); N=means(nph)
# effects
for name,M in [('AEC',A),('NPh',N)]:
 M['wt_ifna']=M.WT_IFNAB_3-M.WT_mock; M['ko_ifna']=M.KO_IFNAB_3-M.KO_mock; M['interaction_ifna']=M.wt_ifna-M.ko_ifna
 M['wt_ifnl']=M.WT_IFNL_3-M.WT_mock; M['ko_ifnl']=M.KO_IFNL_3-M.KO_mock; M['interaction_ifnl']=M.wt_ifnl-M.ko_ifnl
 # filter expressed genes
 M['expr']=M.WT_mock>3
 print(name,'genes expressed',M.expr.sum())
 # top TYK2-dependent IFN-alpha genes in AEC derivation
 cand=M[M.expr & (M.wt_ifna>1) & (M.interaction_ifna>0.75)].copy()
 cand['rank']=cand.wt_ifna+cand.interaction_ifna
 cand=cand.sort_values('rank',ascending=False)
 cand['symbol']=[sym.get(i,'') for i in cand.index]
 print(name,'candidates',len(cand),'top10\n',cand[['symbol','wt_ifna','ko_ifna','interaction_ifna','wt_ifnl','interaction_ifnl']].head(10).to_string())
# signature = top 50 AEC candidates; independent validation in NPh
sig=list(A[A.expr & (A.wt_ifna>1) & (A.interaction_ifna>0.75)].assign(rank=lambda x: A.loc[x.index,'wt_ifna']+A.loc[x.index,'interaction_ifna']).sort_values('rank',ascending=False).head(50).index)
ctl=list(A[A.expr & (A.wt_ifnl>1) & ~A.index.isin(sig)].assign(rank=lambda x: A.loc[x.index,'wt_ifnl']-A.loc[x.index,'interaction_ifnl'].abs()).sort_values('rank',ascending=False).head(50).index)
print('\nsignature n',len(sig),'symbols',[sym.get(x,'') for x in sig])
print('control n',len(ctl),'symbols',[sym.get(x,'') for x in ctl])
# scores = mean z-score of genes across samples in each dataset (independent derivation of signature; NPh validation)
def score(df,genes):
 z=df.loc[genes].sub(df.loc[genes].mean(axis=1),axis=0).div(df.loc[genes].std(axis=1).replace(0,np.nan),axis=0)
 return z.mean(axis=0)
for name,df in [('AEC',aec),('NPh',nph)]:
 s=score(df,sig); c=score(df,ctl)
 tab=pd.DataFrame({'score':s,'control_score':c})
 tab['geno'],tab['treat']=zip(*[grp[i] for i in tab.index])
 print('\n###',name,'score by group')
 print(tab.groupby(['geno','treat'])[['score','control_score']].agg(['mean','std']).round(3).to_string())
 for tr in ['IFNAB_3','IFNL_3']:
  w=tab[(tab.geno=='WT')&(tab.treat==tr)].score; wm=tab[(tab.geno=='WT')&(tab.treat=='mock')].score
  k=tab[(tab.geno=='KO')&(tab.treat==tr)].score; km=tab[(tab.geno=='KO')&(tab.treat=='mock')].score
  print(tr,'WT effect',round(w.mean()-wm.mean(),3),'p',st.ttest_ind(w,wm,equal_var=False).pvalue,'KO effect',round(k.mean()-km.mean(),3),'p',st.ttest_ind(k,km,equal_var=False).pvalue)
 # interaction OLS
 sub=tab[tab.treat.isin(['mock','IFNAB_3'])].copy(); sub['ko']=(sub.geno=='KO').astype(int); sub['ifn']=(sub.treat=='IFNAB_3').astype(int)
 fit=ols('score ~ ko*ifn',data=sub).fit(); print('OLS interaction beta',fit.params['ko:ifn'],'p',fit.pvalues['ko:ifn'])
# output gene lists and effects
A.loc[sig].assign(symbol=[sym.get(x,'') for x in sig]).to_csv('/app/analysis/tables/tyk2_dependent_IFN_signature.csv')
A.loc[ctl].assign(symbol=[sym.get(x,'') for x in ctl]).to_csv('/app/analysis/tables/IFNL_preserved_shared_ISG_signature.csv')
# intersection with Xenium ordinary panel
panel=[r['feature'] for r in __import__('csv').DictReader(open('/app/analysis/logs/GSE352490_panel.csv')) if r['feature_type']=='Gene Expression' and r['probe_class']=='ordinary']
upper={p.upper():p for p in panel}
inter=[(upper.get(sym.get(g,'').upper()),sym.get(g,''),g) for g in sig if sym.get(g,'').upper() in upper]
print('\nXenium intersection of signature',inter)
print('Xenium intersection of control',[(upper.get(sym.get(g,'').upper()),sym.get(g,''),g) for g in ctl if sym.get(g,'').upper() in upper])

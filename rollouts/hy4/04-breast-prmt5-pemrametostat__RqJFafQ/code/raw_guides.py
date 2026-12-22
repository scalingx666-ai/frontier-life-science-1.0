import pandas as pd, numpy as np, json
D='/app/data/depmap/'
g=pd.read_csv(D+'AvanaGuideMap.csv')
pos=set(pd.read_csv(D+'AchillesCommonEssentialControls.csv').Gene)
neg=set(pd.read_csv(D+'AchillesNonessentialControls.csv').Gene)
used=g[g.UsedByChronos.eq(True)].copy()
used['class']=np.where(used.Gene.eq('PRMT5 (10419)'),'PRMT5',np.where(used.Gene.isin(pos),'common',np.where(used.Gene.isin(neg),'nonessential','other')))
sel=used[used['class'].ne('other')].set_index('sgRNA')
print('selected guides',len(sel),sel['class'].value_counts().to_dict(),flush=True)
# streamline raw counts for selected guides only
parts=[]
for ch in pd.read_csv(D+'AvanaRawReadcounts.csv',chunksize=10000,dtype={'sgRNA':str}):
 ch=ch.set_index('sgRNA')
 parts.append(ch[ch.index.isin(sel.index)])
X=pd.concat(parts).astype(np.float32)
X=X.loc[sel.index.intersection(X.index)]
print('raw matrix',X.shape,'columns',X.columns[:3].tolist(),flush=True)
# CPM-like normalized log2 fold change from the matching pDNA batch
pdnacols={c:c for c in X.columns if c.startswith('pDNA_batch_')}
s=pd.read_csv(D+'ScreenSequenceMap.csv')
s=s[(s.Library=='Avana')&(s.SequenceID.isin(X.columns))].copy()
s['pDNA']='pDNA_batch_'+s.pDNABatch
# median-center each replicate on nonessential guides
neg_idx=sel.index[sel['class'].eq('nonessential')]
Y={}
for col in X.columns:
 if col in pdnacols: continue
 row=s[s.SequenceID.eq(col)]
 if len(row)==0 or row.pDNA.iloc[0] not in X.columns: continue
 pc=row.pDNA.iloc[0]
 # normalized counts; +0.5 pseudo count avoids log(0), scale by column sum within used guides
 a=(X[col]+0.5)/X[col].sum()
 b=(X[pc]+0.5)/X[pc].sum()
 lfc=np.log2(a/b)
 Y[col]=lfc-lfc.loc[neg_idx].median()
Y=pd.DataFrame(Y)
print('LFC matrix',Y.shape,flush=True)
Y.to_pickle('/app/analysis/avana_selected_lfc.pkl')
# model-level median of guides per gene, average replicate columns
s2=s[s.SequenceID.isin(Y.columns)][['SequenceID','ModelID','pDNABatch','PassesQC']]
model_lfc={}
for mid,grp in s2.groupby('ModelID'):
 # average replicate LFC per guide, then median guides for each class/gene
 z=Y[grp.SequenceID].mean(axis=1)
 model_lfc[mid]=dict(PRMT5=z[sel['class'].eq('PRMT5')].median(),common=z[sel['class'].eq('common')].median(),nonessential=z[sel['class'].eq('nonessential')].median(),nrep=len(grp))
L=pd.DataFrame(model_lfc).T
L.index.name='ModelID'; L.reset_index().to_csv('/app/analysis/avana_model_lfc.csv',index=False)
print('models',len(L))
print(L.describe().to_string())
d=pd.read_csv('/app/analysis/depmap_cohort.csv').merge(L,on='ModelID',how='inner')
print('correlation raw PRMT5 LFC vs Chronos GE',d[['PRMT5','PRMT5_GE']].corr().iloc[0,1],'n',len(d))
print('correlation raw common LFC vs Chronos GE',d[['common','PRMT5_GE']].corr().iloc[0,1])
print('\nPRMT5 raw LFC by breast group:')
print(d[d.breast_cancer].groupby('ER_meta').PRMT5.agg(['count','mean','std','median']).to_string())
print('\nPRMT5 raw LFC all:',d.PRMT5.describe().to_string())

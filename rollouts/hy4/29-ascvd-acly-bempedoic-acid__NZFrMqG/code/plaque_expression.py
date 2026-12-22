import zipfile, pandas as pd, numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
sdrf=pd.read_csv('/app/data/expression/E-GEOD-43292.sdrf.txt',sep='\t')
meta=sdrf[['Source Name','Derived Array Data File','Characteristics [organism part]','Characteristics [patient]']].drop_duplicates()
z=zipfile.ZipFile('/app/data/expression/E-GEOD-43292.processed.1.zip')
vals={}
for f in z.namelist():
 d=pd.read_csv(z.open(f),sep='\t')
 vals[f]=d.set_index(d.columns[0]).iloc[:,0]
X=pd.DataFrame(vals)
print('matrix',X.shape,'value range',X.values.min(),X.values.max(),'NA',X.isna().sum().sum())
m=meta.set_index('Derived Array Data File').loc[X.columns]
plaque=m.index[m['Characteristics [organism part]']=='Atheroma plaque']
control=m.index[m['Characteristics [organism part]']=='Macroscopically intact tissue']
pairs={int(p):(m.loc[m['Characteristics [patient]']==p].index[m.loc[m['Characteristics [patient]']==p,'Characteristics [organism part]']=='Atheroma plaque'][0],
              m.loc[m['Characteristics [patient]']==p].index[m.loc[m['Characteristics [patient]']==p,'Characteristics [organism part]']=='Macroscopically intact tissue'][0]) for p in m['Characteristics [patient]'].unique()}
print('samples',len(m),'patients',len(pairs),'plaque',len(plaque),'control',len(control))
diff=pd.DataFrame({p:X[a]-X[b] for p,(a,b) in pairs.items()})
# paired tests for all features
t=stats.ttest_1samp(diff,0,axis=1)
q=multipletests(np.nan_to_num(t.pvalue,nan=1),method='fdr_bh')[1]
res=pd.DataFrame({'mean_log2_diff':diff.mean(axis=1),'sd':diff.std(axis=1),'t':t.statistic,'p':t.pvalue,'q':q},index=diff.index)
print('ACLY probeset 8015460:',res.loc[8015460].to_dict())
print('Wilcoxon',stats.wilcoxon(diff.loc[8015460]))
d=diff.loc[8015460]; ci=stats.t.interval(.95,len(d)-1,loc=d.mean(),scale=stats.sem(d))
print('n pairs',len(d),'mean',d.mean(),'95CI',ci,'median',d.median(),'positive',int((d>0).sum()),'of',len(d))
print('ACLY expression plaque',X.loc[8015460,[v[0] for v in pairs.values()]].mean(),'control',X.loc[8015460,[v[1] for v in pairs.values()]].mean())
print('rank by p',int((res.p<res.loc[8015460,'p']).sum()+1),'of',len(res),'BH q rank',int((res.q<res.loc[8015460,'q']).sum()+1))
print('n genes q<0.05',int((res.q<0.05).sum()))
res.sort_values('p').to_csv('/app/analysis/GSE43292_paired_DE.tsv',sep='\t')

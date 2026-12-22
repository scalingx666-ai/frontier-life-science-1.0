import pandas as pd,numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
p='/app/data/GSE96653_non_normalized.txt.gz'
df=pd.read_csv(p,sep='\t')
print('shape',df.shape,'columns',df.columns.tolist())
sig=[c for c in df.columns if c.endswith('AVG_Signal')]; veh=[c for c in sig if c.startswith('Vehicle')]; ril=[c for c in sig if c.startswith('Riluzole')]
print('vehicle',veh,'riluzole',ril)
L=np.log2(df[sig]+1)
df['log2FC_ril_minus_veh']=L[ril].mean(1)-L[veh].mean(1)
t,p=stats.ttest_ind(L[ril],L[veh],axis=1); df['t']=t; df['p']=p; df['q_BH']=multipletests(np.nan_to_num(p,nan=1),method='fdr_bh')[1]
df['mean_vehicle']=df[veh].mean(1); df['mean_riluzole']=df[ril].mean(1)
q=df[df.SYMBOL=='CTSS']
print('\nCTSS probes\n',q[['ID_REF','SYMBOL','mean_vehicle','mean_riluzole','log2FC_ril_minus_veh','t','p','q_BH']+veh+ril].round(5).to_string(index=False))
detv=[c for c in df.columns if c.startswith('Vehicle') and 'Detection' in c]; detr=[c for c in df.columns if c.startswith('Riluzole') and 'Detection' in c]
print('CTSS detection pvals vehicle',q[detv].to_numpy(),'riluzole',q[detr].to_numpy())
print('\ntranscriptome-wide BH q<0.05', (df.q_BH<0.05).sum(),'of',len(df),'CTSS rank by p',int((df.p<q.p.min()).sum())+1)
print('median absolute log2FC',df.log2FC_ril_minus_veh.abs().median(),'CTSS abs log2FC percentile',stats.percentileofscore(df.log2FC_ril_minus_veh.abs(),abs(q.log2FC_ril_minus_veh.iloc[0])))
df[['ID_REF','SYMBOL','mean_vehicle','mean_riluzole','log2FC_ril_minus_veh','p','q_BH']].to_csv('gse96653_diffexpr.csv',index=False)

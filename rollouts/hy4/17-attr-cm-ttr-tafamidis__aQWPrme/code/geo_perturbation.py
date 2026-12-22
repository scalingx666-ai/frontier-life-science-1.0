import pandas as pd, numpy as np, json
from scipy.stats import ttest_1samp, ttest_ind
from statsmodels.stats.multitest import multipletests
p='/app/data/GSE294021_Raw_counts.tsv.gz'
d=pd.read_csv(p,sep='\t',index_col=0)
cols=[c for c in d.columns if not c.endswith('_1-2-3')]
d=d[cols]
meta=[]
for c in cols:
    parts=c.split('_'); prefix=parts[0]; batch=parts[1]; tr=parts[2]
    meta.append({'col':c,'cell':{'CM':'hiPSC-CMs','Huvec':'ECs','ips':'hiPSC-FBs'}[prefix],'batch':prefix+'_'+batch,'tr':tr})
m=pd.DataFrame(meta).set_index('col')
print('=== GSE294021 raw perturbation design ===')
print('samples',len(cols),'genes',d.shape[0])
print(m.groupby(['cell','tr']).size())
# DESeq2 median-of-ratios size factors
cnt=d.values.astype(float); gm=np.exp(np.mean(np.log(cnt+0.5),axis=1))
sf=np.median((cnt+0.5)/gm[:,None],axis=0)
lib=cnt.sum(axis=0); print('size factors range',round(sf.min(),2),round(sf.max(),2),'library sizes',lib.min(),lib.max())
cpm=cnt/sf[None,:]/np.mean(lib/sf)*1e6
log=pd.DataFrame(np.log2(cpm+1),index=d.index,columns=d.columns)
keep=(cpm>1).sum(axis=1)>=3
log=log[keep]; print('genes kept (CPM>1 in >=3)',log.shape[0])
res={}
for cell in ['hiPSC-CMs','ECs','hiPSC-FBs']:
    cc=m[m.cell==cell]; batches=sorted(cc.batch.unique())
    for tr in ['WT','V30M','V122I']:
        diffs=[]
        for b in batches:
            neg=cc[(cc.batch==b)&(cc.tr=='neg')].index[0]; tre=cc[(cc.batch==b)&(cc.tr==tr)].index[0]
            diffs.append(log[tre].values-log[neg].values)
        D=np.array(diffs); mean=D.mean(0); t,pv=ttest_1samp(D,0,axis=0)
        q=multipletests(pv,method='fdr_bh')[1]
        nsig=int(((q<0.05)&(np.abs(mean)>=1)).sum()); nsigq=int((q<0.05).sum())
        res[(cell,tr)]={'n_fdr':nsigq,'n_fdr_effect':nsig,'median_abs_lfc':float(np.median(np.abs(mean))),
                        'mean_abs_lfc':float(np.mean(np.abs(mean)))}
        print(cell,tr,'paired batches',len(batches),'FDR<0.05',nsigq,'FDR<0.05 & |LFC|>=1',nsig,
              'median |LFC|',round(np.median(np.abs(mean)),3))
# permutation null: label a random non-neg condition as pseudo-control per batch, test WT vs pseudo-control
rng=np.random.default_rng(0); nulls=[]
for k in range(20):
    cell='hiPSC-CMs';cc=m[m.cell==cell];batches=sorted(cc.batch.unique());D=[]
    for b in batches:
        idx=cc[cc.batch==b].index.tolist(); wt=cc[(cc.batch==b)&(cc.tr=='WT')].index[0]
        choices=[x for x in idx if x!=wt]; ctrl=rng.choice(choices)
        D.append(log[wt].values-log[ctrl].values)
    D=np.array(D);t,pv=ttest_1samp(D,0,axis=0);q=multipletests(pv,method='fdr_bh')[1]
    nulls.append(int(((q<0.05)&(np.abs(D.mean(0))>=1)).sum()))
print('permutation-label null (20 shuffles, hiPSC-CMs WT): median',np.median(nulls),'range',min(nulls),max(nulls))
# independent dataset GSE175917
q6=pd.read_csv('/app/data/GSE175917_raw_counts.txt.gz',sep='\t',index_col=0)
lib6=q6.values.sum(0);cpm6=q6.values/lib6[None,:]*1e6;l6=np.log2(cpm6+1);keep6=(cpm6>1).sum(1)>=3;l6=l6[keep6]
ut=[i for i,c in enumerate(q6.columns) if 'UT' in c]; tt=[i for i,c in enumerate(q6.columns) if 'TTR' in c]
t,pv=ttest_ind(l6[:,tt],l6[:,ut],axis=1);qv=multipletests(pv,method='fdr_bh')[1];lfc=l6[:,tt].mean(1)-l6[:,ut].mean(1)
print('\n=== GSE175917 independent TTR-deposited substrate perturbation ===')
print('samples',q6.columns.tolist(),'genes kept',l6.shape[0],'FDR<0.05',int((qv<0.05).sum()),'FDR & |LFC|>=1',int(((qv<0.05)&(np.abs(lfc)>=1)).sum()))
json.dump({'GSE294021':{f'{k[0]}|{k[1]}':v for k,v in res.items()},'permutation_null':nulls,'GSE175917':{'fdr':int((qv<0.05).sum()),'fdr_effect':int(((qv<0.05)&(np.abs(lfc)>=1)).sum()),'genes':int(l6.shape[0])}},open('/app/data/geo_perturbation.json','w'),indent=1)

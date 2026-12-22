import pandas as pd,numpy as np
from scipy import stats
D=pd.read_csv('data/GSE214531_sgrna_summary.txt.gz',sep='\t')
print('rows',D.shape,'columns',D.columns.tolist())
C=np.array([[float(v) for v in s.split('/')] for s in D.control_count],dtype=float)
T=np.array([[float(v) for v in s.split('/')] for s in D.treatment_count],dtype=float)
print('replicate shapes',C.shape,T.shape,'control totals',C.sum(0).astype(int),'treatment totals',T.sum(0).astype(int))
print('raw total ratio treatment/control',round(T.sum()/C.sum(),1))
Cn=C/C.sum(0)*1e6; Tn=T/T.sum(0)*1e6
lfc=np.log2((Tn.mean(1)+1)/(Cn.mean(1)+1))
t,p=stats.ttest_ind(np.log2(Tn+1),np.log2(Cn+1),axis=1,equal_var=False)
q=np.ones(len(p)); ok=np.isfinite(p); q[ok]=stats.false_discovery_control(p[ok],method='bh')
D['own_LFC']=lfc; D['own_p']=p; D['own_q']=q
print('deposited LFC vs own normalized LFC Spearman',round(stats.spearmanr(D.LFC,lfc).statistic,3),'own q<.05',int((q<.05).sum()))
print('own LFC quantiles',np.quantile(lfc,[0,.5,.9,.99,1]).round(3))
genes=['HRH1','HRH2','HRH3','HRH4','HDC','HNMT','AOC1','FCER1A','MS4A2','KIT']
for g in genes:
 s=D[D.Gene==g]
 if len(s):
  print('\nGENE',g,'sgRNAs',len(s),'mean own LFC',round(s.own_LFC.mean(),3),'median',round(s.own_LFC.median(),3),'q<.05',int((s.own_q<.05).sum()),'deposited high_in_treatment',s.high_in_treatment.sum())
  print(s[['sgrna','LFC','own_LFC','own_p','own_q','high_in_treatment']].to_string(index=False))
# gene-level test: mean normalized LFC of HRH1 sgRNAs vs random gene sets with same number sgRNAs
def genescore(g): return D.loc[D.Gene==g,'own_LFC'].mean()
scores=D.groupby('Gene').own_LFC.mean(); n=D.Gene.value_counts()
hr=genescore('HRH1'); print('\nHRH1 gene-level score',round(hr,3),'rank',int((scores>hr).sum()),'of',len(scores),'percentile',round(100*(1-(scores>hr).mean()),2))
rng=np.random.default_rng(3); sz=len(D[D.Gene=='HRH1']); null=[]
for _ in range(10000): null.append(rng.choice(lfc,size=sz,replace=False).mean())
print('random-sgRNA permutation p (upper tail)',(np.array(null)>=hr).mean(),'LFC null median',round(np.median(null),3))
# t-test of HRH1 sgRNA LFC vs all sgRNAs
print('MannWhitney HRH1 sgRNA LFC vs all',stats.mannwhitneyu(D.loc[D.Gene=='HRH1','own_LFC'],lfc,alternative='greater').pvalue)

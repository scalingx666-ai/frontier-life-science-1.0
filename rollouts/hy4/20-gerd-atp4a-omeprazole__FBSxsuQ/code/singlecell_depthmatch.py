import pandas as pd,numpy as np
from scipy.stats import fisher_exact,mannwhitneyu
q=pd.read_csv('/app/analysis/tables/GSE157694_selected_cells.tsv.gz',sep='\t')
par=(q.Atp4a__chr7>=3)&(q.Atp4b__chr8>=3)
oth=(~par)&(q.Krt8__chr15>0)
P=q[par].copy();O=q[oth].copy()
used=set();pairs=[]
for _,r in P.iterrows():
 cand=O[(O['sample']==r['sample'])&(~O.index.isin(used))].copy()
 if len(cand)==0:continue
 cand['dist']=abs(np.log10(cand.depth)-np.log10(r.depth))
 j=cand['dist'].idxmin()
 if cand.loc[j,'dist']>0.15:continue
 used.add(j);pairs.append((r.name,j))
pi=[a for a,b in pairs];oi=[b for a,b in pairs]; P=P.loc[pi];O=O.loc[oi]
print('matched pairs',len(pairs),'median depth parietal/control',P.depth.median(),O.depth.median(),'MW p',mannwhitneyu(P.depth,O.depth).pvalue)
print('sample pairs',P['sample'].value_counts().to_dict())
genes=['Hrh2__chr13','Cckbr__chr7','Chrm3__chr13','Hdc__chr2','Gast__chr11','Muc5ac__chr7','Pgc__chr17','Gif__chr19','Actb__chr5']
for g in genes:
 t=[[int((P[g]>0).sum()),int((P[g]==0).sum())],[int((O[g]>0).sum()),int((O[g]==0).sum())]]
 orr,p=fisher_exact(t)
 print(g,'det parietal',round((P[g]>0).mean(),3),'control',round((O[g]>0).mean(),3),'OR',round(orr,2),'p',f'{p:.3g}')

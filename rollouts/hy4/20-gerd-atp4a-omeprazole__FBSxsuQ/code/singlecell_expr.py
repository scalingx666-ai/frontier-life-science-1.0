import glob,pandas as pd,numpy as np,re,os
from scipy.stats import fisher_exact,spearmanr,mannwhitneyu
genes=['Atp4a__chr7','Atp4b__chr8','Hrh2__chr13','Cckbr__chr7','Chrm3__chr13','Hdc__chr2','Gast__chr11','Krt8__chr15','Muc5ac__chr7','Pgc__chr17','Gif__chr19','Actb__chr5']
rows=[]
for f in sorted(glob.glob('/app/data/raw/GSE157694/*.csv.gz')):
 d=pd.read_csv(f,sep='\t',compression='gzip',index_col=0)
 total=d.sum(0)
 rec=pd.DataFrame({'depth':total,'sample':os.path.basename(f).split('_')[0],'region':'Corpus' if 'Corpus' in f else 'Pylorus'})
 for g in genes:
  rec[g]=d.loc[g].astype(float) if g in d.index else 0.0
  rec[g+'_cp10k']=rec[g]/rec['depth']*1e4
 rows.append(rec)
x=pd.concat(rows).reset_index(names='cell')
q=x[x.depth>=500].copy()
print('quality cells',len(q),'of',len(x),'corpus',sum(q.region=='Corpus'),'pylorus',sum(q.region=='Pylorus'),'median depth',q.depth.median())
a=q.Atp4a__chr7>0;b=q.Atp4b__chr8>0
tab=[[int((a&b).sum()),int((a&~b).sum())],[int((~a&b).sum()),int((~a&~b).sum())]]
orr,p=fisher_exact(tab)
print('Atp4a/Atp4b co-detection table',tab,'OR',round(orr,2),'p',p)
print('corpus double-positive',int((a&b&(q.region=='Corpus')).sum()),'/',sum(q.region=='Corpus'),'pylorus',int((a&b&(q.region=='Pylorus')).sum()),'/',sum(q.region=='Pylorus'))
ct=[[int((a&b&(q.region=='Corpus')).sum()),int((~(a&b)&(q.region=='Corpus')).sum())],[int((a&b&(q.region=='Pylorus')).sum()),int((~(a&b)&(q.region=='Pylorus')).sum())]]
print('corpus vs pylorus double+',ct,fisher_exact(ct))
par=(q.Atp4a__chr7>=3)&(q.Atp4b__chr8>=3)
oth=(~par)&(q.Krt8__chr15>0)
print('\nparietal-like',par.sum(),'other epithelial',oth.sum(),'median depths',q.depth[par].median(),q.depth[oth].median(),'depth U p',mannwhitneyu(q.depth[par],q.depth[oth]).pvalue)
for g in genes:
 ga=q[g]
 det_p=(ga[par]>0).mean();det_o=(ga[oth]>0).mean()
 t=[[int((ga[par]>0).sum()),int((ga[par]==0).sum())],[int((ga[oth]>0).sum()),int((ga[oth]==0).sum())]]
 orr,p=fisher_exact(t)
 u,pu=mannwhitneyu(q[g+'_cp10k'][par],q[g+'_cp10k'][oth],alternative='two-sided')
 print(g,'det parietal',round(det_p,3),'other',round(det_o,3),'OR',round(orr,2),'Fisher p',f'{p:.3g}','median CP10K',round(q[g+'_cp10k'][par].median(),2),round(q[g+'_cp10k'][oth].median(),2),'MW p',f'{pu:.3g}')
print('\nnormalized Atp4a vs Atp4b Spearman',spearmanr(q.Atp4a__chr7_cp10k,q.Atp4b__chr8_cp10k))
q.to_csv('/app/analysis/tables/GSE157694_selected_cells.tsv.gz',sep='\t',index=False,compression='gzip')

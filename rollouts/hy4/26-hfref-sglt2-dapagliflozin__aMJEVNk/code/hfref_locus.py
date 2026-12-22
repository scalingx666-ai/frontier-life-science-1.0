import pysam, numpy as np, pandas as pd
from scipy.stats import binomtest, ncx2, chi2
urls={
'GCST90654628':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90654001-GCST90655000/GCST90654628/harmonised/GCST90654628.h.tsv.gz',
'GCST90668010':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90668001-GCST90669000/GCST90668010/harmonised/GCST90668010.h.tsv.gz'}
start,end=31483002-500000,31490860+500000
for acc,u in urls.items():
 tb=pysam.TabixFile(u)
 rows=[r.split('\t') for r in tb.fetch('16',start,end)]
 d=pd.DataFrame(rows,columns=['chrom','pos','ea','oa','beta','se','eaf','p','rsid','n','hm_note','hm_code','variant_id'])
 for c in ['pos','beta','se','p','eaf','n','hm_code']:d[c]=pd.to_numeric(d[c],errors='coerce')
 d=d.dropna(subset=['p','beta','se'])
 # MDE using local median SE and chi-square threshold for 5e-8, 80% power
 thr=chi2.isf(5e-8,1)
 # find noncentrality giving 80% power
 grid=np.linspace(0,100,10001); lam=grid[np.argmin(abs(ncx2.sf(thr,1,grid)-.8))]
 mde=np.exp(np.median(d.se)*np.sqrt(lam))
 print('\n',acc,'locus chr16:',start,'-',end,'n variants',len(d),'n unique rsid',d.rsid.nunique(),'n range',d.n.min(),d.n.max())
 print('min p',d.p.min(),'Bonferroni threshold',0.05/len(d),'variants p<0.05',int((d.p<.05).sum()),'expected',round(.05*len(d),1),'binom p',binomtest(int((d.p<.05).sum()),len(d),.05).pvalue)
 print('min p SNP',d.loc[d.p.idxmin(),['rsid','pos','ea','oa','beta','se','p','eaf','n','hm_code']].to_dict())
 print('top 5:');print(d.nsmallest(5,'p')[['rsid','pos','ea','oa','beta','se','p','eaf']].to_string(index=False))
 print('median SE',round(np.median(d.se),4),'chi2 threshold',round(thr,2),'ncp80',round(lam,2),'80%-power OR at median SE',round(mde,3),'or inverse',round(1/mde,3))
 print('hm_note counts',d.hm_note.value_counts().to_dict(),'hm_code counts',d.hm_code.value_counts().to_dict())
 d.to_csv(f'/app/analysis/{acc}_SLC5A2_locus.tsv',sep='\t',index=False)

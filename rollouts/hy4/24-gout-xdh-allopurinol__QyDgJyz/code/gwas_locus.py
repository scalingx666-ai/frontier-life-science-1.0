import pysam,pandas as pd,numpy as np
cols=['chromosome','base_pair_location','effect_allele','other_allele','beta','standard_error','effect_allele_frequency','p_value']
urls={'urate':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90319001-GCST90320000/GCST90319904/harmonised/GCST90319904.h.tsv.gz','gout':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90428001-GCST90429000/GCST90428600/harmonised/GCST90428600.h.tsv.gz','ukb_exome_urate':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90079001-GCST90080000/GCST90079045/harmonised/GCST90079045.h.tsv.gz'}
out={}
for n,u in urls.items():
 f=pysam.TabixFile(u); rows=[]
 for r in f.fetch('2',30800000,32000000):
  z=r.split('\t'); rows.append(z[:8])
 f.close()
 d=pd.DataFrame(rows,columns=cols)
 for c in cols[4:]: d[c]=pd.to_numeric(d[c],errors='coerce')
 d['base_pair_location']=d.base_pair_location.astype(int)
 d['z']=d.beta/d.standard_error
 d.to_csv(f'/app/analysis/tables/gwas_locus_{n}.tsv',sep='\t',index=False)
 out[n]=d
 print('\n',n,'rows',len(d),'min p',d.p_value.min(),'n p<5e-8',(d.p_value<5e-8).sum())
 print(d.nsmallest(10,'p_value')[cols+['z']].to_string(index=False))

import pandas as pd, glob, numpy as np
urate=pd.read_csv('/app/data/raw/GCST90083031.tsv.gz',sep='\t')
urate['mask']=urate.effect_allele.str.extract(r'^(M[13])\.')[0]
urate['threshold']=urate.effect_allele.str.split('.').str[-1]
urate['gene']=urate.Name.str.extract(r'^(.*?)\(ENSG')[0]
x=urate[urate.gene=='XDH']
print('URATE total tests',len(urate),'genes',urate.gene.nunique(),'Bonferroni',0.05/len(urate))
print(x[['effect_allele','beta','standard_error','effect_allele_frequency','p_value','ci_lower','ci_upper']].to_string(index=False))
for mask in ['M1','M3']:
 for th in ['0001','001','01','1','singleton']:
  z=urate[(urate.mask==mask)&(urate.threshold==th)]
  xx=z[z.gene=='XDH']
  if len(xx):
   p=xx.p_value.iloc[0]; rank=(z.p_value<p).sum()+1; sig=(z.p_value<0.05/len(urate)).sum()
   print('rank',mask,th,'ngenes',len(z),'rank',rank,'p',p,'beta',xx.beta.iloc[0],'n Bonf genes',sig)
for f in sorted(glob.glob('/app/data/raw/GCST9008*.tsv.gz')):
 if '90083031' in f: continue
 d=pd.read_csv(f,sep='\t'); d['gene']=d.Name.astype(str).str.extract(r'^(.*?)\(ENSG')[0]
 y=d[d.gene=='XDH'].copy(); y['logOR']=np.log(y.odds_ratio)
 print('\nGOUT',f.split('/')[-1],'tests',len(d),'genes',d.gene.nunique(),'Bonf',0.05/len(d),'trait',d.Trait.iloc[0])
 print(y[['effect_allele','odds_ratio','standard_error','effect_allele_frequency','p_value','ci_lower','ci_upper','logOR']].to_string(index=False))
 for th in ['M1.1','M3.1']:
  z=d[d.effect_allele==th]; yy=y[y.effect_allele==th]
  if len(yy):
   p=yy.p_value.iloc[0]; print(th,'ngenes',len(z),'rank',(z.p_value<p).sum()+1,'Bonf genes',(z.p_value<0.05/len(d)).sum())

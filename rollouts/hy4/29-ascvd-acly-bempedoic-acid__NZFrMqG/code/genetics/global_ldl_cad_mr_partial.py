import pandas as pd,numpy as np,pysam,requests,zlib
from scipy.stats import norm,chi2
S=pd.read_csv('/app/data/genetics/LDL_GLGC_partial_signif.tsv',sep='\t')
print('genome-wide significant LDL rows',len(S),'chromosomes',sorted(S.chromosome.unique().tolist(),key=str))
S=S[(S.effect_allele_frequency>0.01)&(S.effect_allele_frequency<0.99)&(S.standard_error>0)&(S.standard_error<0.1)].copy()
S['palindrome']=((S.effect_allele=='A')&(S.other_allele=='T'))|((S.effect_allele=='T')&(S.other_allele=='A'))|((S.effect_allele=='G')&(S.other_allele=='C'))|((S.effect_allele=='C')&(S.other_allele=='G'))
S=S[~(S.palindrome&(S.effect_allele_frequency>0.4))]
print('after QC',len(S))
# distance-based clumping: 500 kb, keep strongest p; also require >1Mb separation to be conservative
sel=[]
for chrom,g in S.groupby('chromosome',sort=False):
 for r in g.sort_values('p_value').itertuples():
  if all(not (c==chrom and abs(r.base_pair_location-p)<1000000) for c,p in sel): sel.append((chrom,r.base_pair_location))
print('independent instruments >1Mb',len(sel))
S['selected']=[(c,p) in sel for c,p in zip(S.chromosome,S.base_pair_location)]
I=S[S.selected].copy()
url='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132314/harmonised/GCST90132314.h.tsv.gz'
b=requests.get(url,headers={'Range':'bytes=0-50000'}).content;cols=zlib.decompressobj(31).decompress(b).decode().splitlines()[0].split('\t')
f=pysam.TabixFile(url,index='/app/data/genetics/CAD_Aragam.h.tsv.gz.tbi');rows=[]
for r in I.itertuples():
 chrom=str(r.chromosome);pos=int(r.base_pair_location)
 lines=[]
 for attempt in range(5):
  try:
   lines=list(f.fetch(chrom,pos-1,pos));break
  except (ValueError,OSError):
   try:f.close()
   except Exception:pass
   f=pysam.TabixFile(url,index='/app/data/genetics/CAD_Aragam.h.tsv.gz.tbi')
 if attempt==4: continue
 for line in lines:
  x=dict(zip(cols,line.split('\t')))
  if int(x['base_pair_location'])!=pos: continue
  flip=False
  if x['effect_allele']==r.effect_allele and x['other_allele']==r.other_allele:pass
  elif x['effect_allele']==r.other_allele and x['other_allele']==r.effect_allele:flip=True
  else:continue
  beta=float(x['beta']);beta=-beta if flip else beta
  eaf=float(x['effect_allele_frequency']);eaf=1-eaf if flip else eaf
  if abs(eaf-r.effect_allele_frequency)>0.15:continue
  rows.append((r.variant_id,r.rsid,chrom,pos,r.effect_allele,r.other_allele,r.beta,r.standard_error,r.p_value,r.effect_allele_frequency,beta,float(x['standard_error']),float(x['p_value']),eaf))
C=pd.DataFrame(rows,columns=['variant_id','rsid','chrom','pos','ea','oa','beta_ldl','se_ldl','p_ldl','eaf_ldl','beta_cad','se_cad','p_cad','eaf_cad'])
print('CAD matched instruments',len(C),'LDL betas range',C.beta_ldl.min(),C.beta_ldl.max(),'CAD p min',C.p_cad.min())
C.to_csv('/app/data/genetics/global_LDL_CAD_instruments_partial.tsv',sep='\t',index=False)
# fixed-effect IVW, MR-Egger, weighted median
x=C.beta_ldl.values;y=C.beta_cad.values;s=C.se_cad.values;w=1/s**2
theta=np.sum(w*x*y)/np.sum(w*x*x);se=np.sqrt(1/np.sum(w*x*x));z=theta/se;p=2*norm.sf(abs(z))
q=np.sum(w*(y-theta*x)**2);print('IVW beta LDL SD -> CAD logOR',theta,'se',se,'z',z,'p',p,'OR',np.exp(theta),'CI',theta-1.96*se,theta+1.96*se,'Q',q,'Qdf',len(C)-1,'Qp',chi2.sf(q,len(C)-1))
# multiplicative random effects se inflation
tau=max(0,(q-(len(C)-1))/np.sum(w*x*x));print('tau2',tau)
# MR Egger regression y/x on 1/x weighted by inverse variance of y/x; approximate orientation
X=np.column_stack([np.ones(len(C)),x]);W=np.diag(w);betaeg=np.linalg.solve(X.T@W@X,X.T@W@y);cov=np.linalg.pinv(X.T@W@X)
print('MR-Egger slope',betaeg[1],'se',np.sqrt(cov[1,1]),'intercept',betaeg[0],'intercept se',np.sqrt(cov[0,0]),'intercept p',2*norm.sf(abs(betaeg[0]/np.sqrt(cov[0,0]))))
# weighted median (simple)
order=np.argsort(y/x);wm=[]
wz=w*x*x; cum=np.cumsum(wz[order])/np.sum(wz);k=np.searchsorted(cum,0.5);print('weighted median', (y/x)[order][min(k,len(C)-1)])
# leave-one-out IVW range
loo=[np.sum(np.delete(w,i)*np.delete(x,i)*np.delete(y,i))/np.sum(np.delete(w,i)*np.delete(x,i)**2) for i in range(len(C))]
print('leave-one-out beta range',min(loo),max(loo))
# local locus GLS test of consistency with global theta
loc=pd.read_csv('/app/data/genetics/ACLY_locus_aligned_LDL_eQTL_CAD.tsv',sep='\t')
loc=loc.dropna(subset=['beta_cad','se_cad','beta_alt','se']).reset_index(drop=True)
D=np.load('/app/data/genetics/1000G_EUR_chr17_dosages.npy');R=np.corrcoef(D[loc.row.astype(int).values]);Om=np.diag(loc.se_cad)@R@np.diag(loc.se_cad);Oi=np.linalg.pinv(Om)
bx=loc.beta_alt.values;by=loc.beta_cad.values;one=np.ones(len(loc));resid=by-theta*bx
est=(one@Oi@resid)/(one@Oi@one);ese=np.sqrt(1/(one@Oi@one));print('local CAD residual intercept vs global-LDL prediction',est,'se',ese,'z',est/ese,'p',2*norm.sf(abs(est/ese)))
# power of local ACLY-locus LDL->CAD IVW MR at global theta
locse=0.3866919837009041 # from eQTL-CS-leads local MR output
print('local IVW se',locse,'power to detect global beta',norm.cdf(abs(theta)/locse-1.96)+norm.cdf(-abs(theta)/locse-1.96))

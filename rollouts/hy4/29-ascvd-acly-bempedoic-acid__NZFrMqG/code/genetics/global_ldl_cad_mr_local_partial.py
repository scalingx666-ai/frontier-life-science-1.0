import pandas as pd,numpy as np
from scipy.stats import norm,chi2
I=pd.read_csv('/app/data/genetics/global_LDL_instruments_partial.tsv',sep='\t')
C=pd.read_csv('/app/data/genetics/CAD_2018_global_instrument_rows_partial.tsv',sep='\t',low_memory=False)
print('LDL instrument candidates',len(I),'CAD rows',len(C))
C['key']=C.chromosome.astype(str)+':'+C.base_pair_location.astype(str)
I['key']=I.chromosome.astype(str)+':'+I.base_pair_location.astype(str)
m=I.merge(C[['key','effect_allele','other_allele','beta','standard_error','p_value','af','n']],on='key',suffixes=('_ldl','_cad'))
print('joined',len(m))
flip=(m.effect_allele_cad==m.other_allele_ldl)&(m.other_allele_cad==m.effect_allele_ldl)
keep=((m.effect_allele_cad==m.effect_allele_ldl)&(m.other_allele_cad==m.other_allele_ldl))|flip
m=m[keep].copy();m['beta_cad']=np.where(flip.loc[m.index],-m.beta_cad,m.beta_cad);m['se_cad']=m.standard_error_cad
# drop palindromic SNPs entirely for orientation safety
pal=((m.effect_allele_ldl=='A')&(m.other_allele_ldl=='T'))|((m.effect_allele_ldl=='T')&(m.other_allele_ldl=='A'))|((m.effect_allele_ldl=='G')&(m.other_allele_ldl=='C'))|((m.effect_allele_ldl=='C')&(m.other_allele_ldl=='G'))
print('palindromic dropped',pal.sum());m=m[~pal]
print('final instruments',len(m),'chroms',sorted(m.chromosome.unique().tolist(),key=str),'CAD beta range',m.beta_cad.min(),m.beta_cad.max(),'CAD p min',m.p_value_cad.min())
m.to_csv('/app/data/genetics/global_LDL_CAD2018_instruments_partial.tsv',sep='\t',index=False)
x=m.beta_ldl.values;y=m.beta_cad.values;s=m.se_cad.values;w=1/s**2
theta=np.sum(w*x*y)/np.sum(w*x*x);se=np.sqrt(1/np.sum(w*x*x));z=theta/se;p=2*norm.sf(abs(z));q=np.sum(w*(y-theta*x)**2)
print('IVW beta LDL SD -> CAD logOR',theta,'se',se,'z',z,'p',p,'OR',np.exp(theta),'CI',theta-1.96*se,theta+1.96*se,'Q',q,'Qdf',len(m)-1,'Qp',chi2.sf(q,len(m)-1))
tau=max(0,(q-(len(m)-1))/np.sum(w*x*x));print('tau2',tau,'random-effects se',np.sqrt(1/np.sum(w*x*x/(1+tau*w*x*x))))
X=np.column_stack([np.ones(len(m)),x]);W=np.diag(w);be=np.linalg.solve(X.T@W@X,X.T@W@y);cov=np.linalg.pinv(X.T@W@X)
print('MR-Egger slope',be[1],'se',np.sqrt(cov[1,1]),'intercept',be[0],'intercept se',np.sqrt(cov[0,0]),'intercept p',2*norm.sf(abs(be[0]/np.sqrt(cov[0,0]))))
rat=y/x;order=np.argsort(rat);wz=w*x*x;cum=np.cumsum(wz[order])/np.sum(wz);k=np.searchsorted(cum,.5);print('weighted median',rat[order][min(k,len(m)-1)])
loo=[np.sum(np.delete(w,i)*np.delete(x,i)*np.delete(y,i))/np.sum(np.delete(w,i)*np.delete(x,i)**2) for i in range(len(m))]
print('leave-one-out beta range',min(loo),max(loo))
# local 2022 CAD locus: compare local IVW slope with global positive-control slope
local_beta=0.11037773217371638; local_se=0.3866919837009041
zdiff=(local_beta-theta)/np.sqrt(local_se**2+se**2)
print('difference local vs global LDL->CAD beta',local_beta-theta,'z',zdiff,'p',2*norm.sf(abs(zdiff)))
print('power of local ACLY-locus LDL->CAD IVW to detect global beta',norm.cdf(abs(theta)/local_se-1.96)+norm.cdf(-abs(theta)/local_se-1.96))

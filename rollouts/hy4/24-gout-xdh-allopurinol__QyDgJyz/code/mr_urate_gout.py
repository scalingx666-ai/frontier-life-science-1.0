import pysam,pandas as pd,numpy as np,statsmodels.api as sm
from scipy import stats
u='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90428001-GCST90429000/GCST90428600/harmonised/GCST90428600.h.tsv.gz'
f=pysam.TabixFile(u)
x=pd.read_csv('/app/analysis/tables/urate_instruments_distance_clumped.tsv',sep='\t')
rows=[]
for _,r in x.iterrows():
 found=[]
 for rec in f.fetch(str(r.chromosome),int(r.base_pair_location)-1,int(r.base_pair_location)):
  z=rec.split('\t')
  if int(z[1])!=int(r.base_pair_location): continue
  ea,oa,b,se,eaf,p=z[2],z[3],float(z[4]),float(z[5]),float(z[6]),float(z[7])
  flip=1
  if (ea,oa)==(r.other_allele,r.effect_allele): b=-b; eaf=1-eaf; ea,oa=r.effect_allele,r.other_allele
  if (ea,oa)==(r.effect_allele,r.other_allele): found.append((ea,oa,b,se,eaf,p))
 if len(found)==1:
  ea,oa,b,se,eaf,p=found[0]
  rows.append(dict(chromosome=r.chromosome,pos=r.base_pair_location,ea=r.effect_allele,oa=r.other_allele,betaX=float(r.beta),seX=float(r.standard_error),eafX=float(r.effect_allele_frequency),pX=float(r.p_value),betaY=b,seY=se,eafY=eaf,pY=p))
d=pd.DataFrame(rows)
print('instruments',len(x),'matched in gout',len(d))
d['theta']=d.betaY/d.betaX; d['se_theta']=d.seY/d.betaX.abs(); d['w']=1/d.se_theta**2; d['F']=(d.betaX/d.seX)**2
d.to_csv('/app/analysis/tables/mr_instruments_matched.tsv',sep='\t',index=False)
print('EAF max abs diff',np.abs(d.eafX-d.eafY).max(),'median',np.abs(d.eafX-d.eafY).median())
print('min F',d.F.min(),'median F',d.F.median())
print('sign concordance betaY vs betaX',np.mean(np.sign(d.betaY)==np.sign(d.betaX)),'nominally significant same direction',((d.pY<0.05)&(np.sign(d.betaY)==np.sign(d.betaX))).sum(),'of',len(d))
# IVW
Q=(d.w*(d.theta-np.average(d.theta,weights=d.w))**2).sum(); df=len(d)-1; pQ=stats.chi2.sf(Q,df)
ivw=np.average(d.theta,weights=d.w); se=1/np.sqrt(d.w.sum()); se_rand=se*max(1,np.sqrt(Q/df))
print('\nIVW logOR per exposure beta unit',ivw,'SE fixed',se,'SE random',se_rand,'OR fixed',np.exp(ivw),'CI',np.exp(ivw-1.96*se_rand),np.exp(ivw+1.96*se_rand),'p',2*stats.norm.sf(abs(ivw/se_rand)))
print('Cochran Q',Q,'df',df,'p',pQ,'I2',max(0,(Q-df)/Q))
# MR Egger regression betaY on betaX
m=sm.WLS(d.betaY,sm.add_constant(d.betaX),weights=1/d.seY**2).fit()
print('\nMR-Egger slope',m.params.betaX,'SE',m.bse.betaX,'p',m.pvalues.betaX,'intercept',m.params.const,'intercept p',m.pvalues.const)
# weighted median
def wmedian(v,w):
 o=np.argsort(v); v=v[o]; w=w[o]; return v[np.searchsorted(np.cumsum(w),w.sum()/2)]
wm=wmedian(d.theta.values,d.w.values); print('weighted median',wm,'OR',np.exp(wm))
# leave-one-out
loo=[]
for i in range(len(d)):
 z=d.drop(d.index[i]); loo.append(np.average(z.theta,weights=z.w))
print('LOO IVW min',min(loo),'max',max(loo),'full',ivw)
# Steiger approximate variance explained
N_X=219768+677373+132182; N_Y=642075
d['r2X']=(d.betaX/d.seX)**2/N_X
d['r2Y']=(d.betaY/d.seY)**2/N_Y
print('Steiger r2X>r2Y',int((d.r2X>d.r2Y).sum()),'of',len(d),'mean r2X',d.r2X.mean(),'mean r2Y',d.r2Y.mean())

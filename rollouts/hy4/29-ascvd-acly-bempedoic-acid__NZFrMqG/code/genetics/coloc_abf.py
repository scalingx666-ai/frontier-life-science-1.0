import pandas as pd, numpy as np
from scipy.special import logsumexp
L=pd.read_csv('/app/data/genetics/LDL_1000G_aligned.tsv',sep='\t')
E=pd.read_csv('/app/data/genetics/eqtlgen_ACLY_full.tsv',sep='\t')
A=pd.read_csv('/app/data/genetics/eqtlgen_ACLY_full_AF.tsv',sep='\t')
E=E.merge(A[['SNP','AlleleA','AlleleB','AlleleB_all','hg19_pos']],on='SNP',how='left')
# eQTL allele frequency for AssessedAllele
E['af_assessed']=np.where(E.AssessedAllele==E.AlleleB,E.AlleleB_all,1-E.AlleleB_all)
# merge with LDL aligned via b37 position and 1000G allele pair
E['pos37']=E.SNPPos
m=L.merge(E,on='pos37',suffixes=('','_eqtl'))
m=m[((m.ref==m.AssessedAllele)&(m.alt==m.OtherAllele)) | ((m.ref==m.OtherAllele)&(m.alt==m.AssessedAllele))].copy()
m['z_eqtl_alt']=np.where(m.AssessedAllele==m.alt,m.Zscore,-m.Zscore)
m['af_eqtl_alt']=np.where(m.AssessedAllele==m.alt,m.af_assessed,1-m.af_assessed)
af=np.clip(m.eaf_alt_inferred,0.001,0.999)
m['se_eqtl']=1/np.sqrt(2*m.NrSamples*af*(1-af))
m['beta_eqtl']=m.z_eqtl_alt*m.se_eqtl
print('common variants',len(m),'pos37 range',m.pos37.min(),m.pos37.max(),'LDL minp',m.p.min(),'eQTL minp',m.Pvalue.min())
print('allele-frequency agreement max abs diff',np.abs(m.eaf_alt_inferred-m.af_eqtl_alt).max(),'median',np.abs(m.eaf_alt_inferred-m.af_eqtl_alt).median())
print('direction concordance',np.mean(np.sign(m.beta_alt)==np.sign(m.beta_eqtl)))
# Wakefield approximate Bayes factors on observed beta/se scales
def logbf(beta,se,W):
 V=se**2; r=W/(V+W)
 return 0.5*(np.log(1-r)+((beta/se)**2)*r)
def coloc(w1,w2,p1=1e-4,p2=1e-4,p12=1e-5):
 l1=logbf(m.beta_alt,m.se,w1**2).values; l2=logbf(m.beta_eqtl,m.se_eqtl,w2**2).values
 n=len(l1)
 sums=[0.0, # H0
       np.log(p1)-np.log(n)+logsumexp(l1),
       np.log(p2)-np.log(n)+logsumexp(l2),
       np.log(p1*p2)-2*np.log(n)+logsumexp(l1)+logsumexp(l2),
       np.log(p12)-np.log(n)+logsumexp(l1+l2)]
 # approximate H0 prior remainder
 sums[0]=np.log(max(1-p1-p2-p1*p2-p12,1e-9))
 post=np.exp(np.array(sums)-logsumexp(sums))
 top=np.argmax(l1+l2)
 return post, m.rsid.iloc[top], (l1+l2)[top]-logsumexp(l1+l2), m.iloc[top]
print('\nPrior grid: W_LDL, W_eQTL, p12, PP.H0..H4, top SNP, PPsnp')
for w1 in [0.005,0.01,0.02,0.05]:
 for w2 in [0.1,0.15,0.2]:
  p,rs,pp,r=coloc(w1,w2)
  print(f'w1={w1:.3f} w2={w2:.2f} p12=1e-5 H0-H4={np.round(p,4)} top={rs} snpPP={np.exp(pp):.3f} LDLp={r.p:.2g} eQTLp={r.Pvalue:.2g}')
print('\nSensitivity to p12 at w1=.01,w2=.15')
for p12 in [1e-4,1e-5,1e-6,1e-7]:
 p,rs,pp,r=coloc(.01,.15,p12=p12); print('p12',p12,'H4',round(p[4],4),'top',rs,'snpPP',round(np.exp(pp),3))

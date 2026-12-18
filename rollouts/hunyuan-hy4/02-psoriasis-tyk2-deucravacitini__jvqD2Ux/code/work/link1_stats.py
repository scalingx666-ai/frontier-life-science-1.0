import pandas as pd, numpy as np, pickle
from scipy.stats import chi2
fin=pd.read_csv('tables/finngen_R10_psoriasis_TYK2region.tsv',sep='\t')
fin['key']=fin.chrom.astype(str)+":"+fin.pos.astype(str)+":"+fin.ref+":"+fin.alt
LD=pickle.load(open('work/finngen_1000G_EUR_LD.pkl','rb')); R=LD['R']; keys=LD['keys']; G=LD['G']
def stats(rs):
    x=fin[fin.rsids==rs].iloc[0]; b=x.beta; se=x.sebeta
    return dict(rsid=rs,pos=x.pos,af=x.af_alt,af_case=x.af_alt_cases,af_ctrl=x.af_alt_controls,
                beta=b,se=se,OR=np.exp(b),OR_lo=np.exp(b-1.96*se),OR_hi=np.exp(b+1.96*se),
                z=b/se,p=x.pval,eur_af=G[keys.index(x.key)].mean()/2 if x.key in keys else None)
for rs in ['rs34536443','rs12720356','rs2304256','rs35251378','rs11085727']: print(stats(rs))
print('\nEffective N from se & maf (unrelated common variants):')
for rs in ['rs35251378','rs280497','rs34536443','rs12720356']:
    x=fin[fin.rsids==rs].iloc[0]; print(rs,round(1/(2*x.af_alt*(1-x.af_alt)*x.sebeta**2)))
print('\nLD r/r2 among candidate functional variants:')
sel=['19:10352442:G:C','19:10359299:A:C','19:10364976:C:A','19:10349293:G:A','19:10380329:C:G']
for a in sel:
  for b in sel:
    if a<b:
      i,j=keys.index(a),keys.index(b); print(a,b,'r',round(R[i,j],3),'r2',round(R[i,j]**2,3))
# allelic goodness-of-fit check using case/control AFs (2x2 test invert log OR)
print('\nSanity: ORs from marginal case/control allele frequencies assuming Neff=9637 cases-equivalent')
n=9637
for rs in ['rs34536443','rs12720356']:
    x=fin[fin.rsids==rs].iloc[0]; p1,p0=x.af_alt_cases,x.af_alt_controls
    orr=(p1/(1-p1))/(p0/(1-p0)); print(rs,'OR from AFs',round(orr,3),'vs exp(beta)',round(np.exp(x.beta),3))
# independent signals: P1104A vs I684S conditional z

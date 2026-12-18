import pandas as pd,numpy as np,pickle
from scipy.stats import chi2
fin=pd.read_csv('tables/finngen_R10_psoriasis_TYK2region.tsv',sep='\t')
fin['key']=fin.chrom.astype(str)+":"+fin.pos.astype(str)+":"+fin.ref+":"+fin.alt
LD=pickle.load(open('work/finngen_1000G_EUR_LD.pkl','rb'))
keys=LD['keys']; R=LD['R']; G=LD['G']
ok=np.array([G[i].std()>0 and G[i].mean()/2>0.005 for i in range(len(keys))])
keys2=[k for k,o in zip(keys,ok) if o]; R2=R[np.ix_(ok,ok)]; R2=.95*R2+.05*np.eye(len(keys2))
f=fin.set_index('key').loc[keys2]; z=(f.beta/f.sebeta).values
# IVW Mendelian randomization of two near-independent missense instruments (a scale-free "reduced TYK2 function" exposure)
inst=['19:10352442:G:C','19:10359299:A:C']
i=[keys2.index(k) for k in inst]; b=f.beta.values[i]; se=f.sebeta.values[i]
w=1/se**2; m=(w*b).sum()/w.sum(); sem=np.sqrt(1/w.sum()); Q=(w*(b-m)**2).sum()
import statsmodels.api as sm
print('Random-effects (DerSimonian-Laird) OR', np.exp(m), 'tau2=', max(0,(Q-1)/(w.sum()-w.dot(w)/w.sum())))
print('Instruments', [(f.rsids.values[j],inst[t]) for t,j in enumerate(i)],'r2(1000G EUR)=',R2[i[0],i[1]]**2)
print('IVW beta',round(m,4),'OR',round(np.exp(m),4),'95%CI',round(np.exp(m-1.96*sem),4),round(np.exp(m+1.96*sem),4),'z',round(m/sem,2),'p',chi2.sf((m/sem)**2,1),'Cochran Q',round(Q,3),'Q p',chi2.sf(Q,1))
# eQTL-based MR using top blood eQTL instrument(s), Wald ratio (direction check)
e=pd.read_csv('tables/eqtl/QTD000373_TYK2.tsv',sep='\t'); e['key']='19:'+e.position.astype(str)+':'+e.ref+':'+e.alt
ov=e.merge(fin[['key','rsids','pval','beta','sebeta']],on='key',suffixes=('_eqtl','_gwas'))
top=ov.sort_values('pvalue').iloc[0]
print('\nTop blood cis-eQTL',top[['rsid','key','beta_eqtl','se','pvalue','beta_gwas','sebeta','pval']].to_dict())
wald=top.beta_gwas/top.beta_eqtl; sewald=np.sqrt((top.sebeta/top.beta_eqtl)**2+(top.beta_gwas*top.se/top.beta_eqtl**2)**2)
print('Wald ratio (psoriasis logOR per 1 unit TYK2 expression)',round(wald,4),'SE',round(sewald,4),'p',chi2.sf((wald/sewald)**2,1))
# control: neighboring PDE4A lead SNP (independent of TYK2 signals?)
def cond(z,R,sel):
    a=R[:,sel]; Rss=R[np.ix_(sel,sel)]; coef=np.linalg.solve(Rss,z[sel])
    v=np.diag(a@np.linalg.solve(Rss,a.T)); return (z-a@coef)/np.sqrt(np.maximum(1-v,1e-6)),coef
sel=[keys2.index('19:10352442:G:C'),keys2.index('19:10359299:A:C'),keys2.index('19:10349293:G:A')]
zc,coef=cond(z,R2,sel)
print('\nConditional p-values after conditioning on 3 lead TYK2-region variants:')
for k,label in [('19:10352442:G:C','P1104A'),('19:10359299:A:C','I684S'),('19:10420548:G:C','PDE4A lead rs753859'),('19:10364976:C:A','V362F')]:
    if k in keys2:
        j=keys2.index(k); print(' ',label,k,'z',round(zc[j],2),'p',f'{chi2.sf(zc[j]**2,1):.3g}','(marginal p',f'{f.pval.values[j]:.3g})')

exec(open('/app/analysis/genetics/coloc_abf.py').read().split('# Wakefield')[0])
import numpy as np
from scipy.stats import norm
D=np.load('/app/data/genetics/1000G_EUR_chr17_dosages.npy')
m=m.reset_index(drop=True)
R=np.corrcoef(D[m.row.astype(int).values])
m['z_ldl']=m.beta_alt/m.se
z1=m.z_ldl.values; z2=m.z_eqtl_alt.values
i1=z1.argmin(); i2=z2.argmin() # both negative effects
print('lead LDL',m.loc[i1,['rsid','pos37','p','z_ldl','z_eqtl_alt']].to_dict())
print('lead eQTL',m.loc[i2,['rsid','pos37','Pvalue','z_ldl','z_eqtl_alt']].to_dict())
r=R[i1,i2]; print('LD r between leads',r,'r2',r*r)
for name,z,i,j in [('LDL conditioned on eQTL lead',z1,i1,i2),('eQTL conditioned on LDL lead',z2,i2,i1)]:
 zc=(z-R[i,j]*z[j])/np.sqrt(1-R[i,j]**2)
 print(name,'lead z',z[i],'conditional z',zc[i],'p',2*norm.sf(abs(zc[i])))
 # strongest conditional elsewhere
 k=np.argmax(np.abs(zc)); print(' strongest conditional',m.loc[k,'rsid'],'z',zc[k],'p',2*norm.sf(abs(zc[k])))
# effective independent tests from eigenvalues of LD matrix
ev=np.linalg.eigvalsh(R); print('eigenvalue effective rank (var>1)',sum(ev>1),'entropy effective number',round(np.exp(-(ev[ev>0]*np.log(ev[ev>0])).sum()),1) if False else None)

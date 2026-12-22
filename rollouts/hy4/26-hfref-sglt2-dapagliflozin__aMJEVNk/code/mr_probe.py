import pandas as pd,numpy as np
from scipy.stats import norm
# independent GTEx cis-eQTL for chr16_31484552_G_A_b38 (rs9934336), from GTEx independent tar
eqtls=[('Lung',0.521986,0.0450908),('Pancreas',0.566023,0.073951)]
out={'GCST90654628':(-0.0126,0.0120),'GCST90668010':(-0.0485,0.0373)}
for tissue,bx,sex in eqtls:
 F=(bx/sex)**2
 print('\n',tissue,'eQTL beta',bx,'se',sex,'F',round(F,1))
 for acc,(by,sey) in out.items():
  theta=by/bx
  # first-order delta method including both uncertainty terms
  se=np.sqrt((sey/bx)**2+(by*sex/bx**2)**2)
  z=theta/se;p=2*norm.sf(abs(z));ci=(theta-1.96*se,theta+1.96*se)
  print(acc,'Wald',round(theta,4),'SE',round(se,4),'p',round(p,4),'95CI',tuple(round(x,4) for x in ci),'OR per expression unit',round(np.exp(theta),4))

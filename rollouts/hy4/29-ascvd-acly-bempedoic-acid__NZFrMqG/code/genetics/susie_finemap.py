exec(open('/app/analysis/genetics/coloc_abf.py').read().split('# Wakefield')[0])
import numpy as np, pysusie, pandas as pd
D=np.load('/app/data/genetics/1000G_EUR_chr17_dosages.npy'); m=m.reset_index(drop=True)
R=np.corrcoef(D[m.row.astype(int).values]); R=(R+R.T)/2
z_ldl=(m.beta_alt/m.se).values; z_eqtl=m.z_eqtl_alt.values
for name,z,N in [('LDL',z_ldl,1320016),('ACLY_eQTL',z_eqtl,31529)]:
 print('\n===',name,'N',N,'max |z|',np.abs(z).max())
 fit=pysusie.susie_suff_stat(N*R,np.sqrt(N)*z,N,N,L=10,scaled_prior_variance=0.2,estimate_residual_variance=False,residual_variance=1,estimate_prior_variance=True,standardize=True,max_iter=100,coverage=0.95)
 cs=pysusie.susie_get_cs(fit,Xcorr=R)
 pip=pysusie.susie_get_pip(fit)
 print('niter',pysusie.susie_get_niter(fit),'converged',getattr(fit,'converged','NA'),'prior_variance',pysusie.susie_get_prior_variance(fit),'sets',cs.keys() if isinstance(cs,dict) else cs)
 if isinstance(cs,dict): print('cs',cs.get('cs'))
 out=pd.DataFrame({'rsid':m.rsid,'pos37':m.pos37,'z':z,'pip':pip})
 print(out.nlargest(10,'pip').to_string(index=False))
 out.to_csv(f'/app/data/genetics/susie_{name}_pip.tsv',sep='\t',index=False)

exec(open('/app/analysis/genetics/coloc_abf.py').read().split('# Wakefield')[0])
import numpy as np,pandas as pd
from scipy.stats import chi2,norm
C=pd.read_csv('/app/data/genetics/CAD_Aragam_chr17_41-43Mb.tsv',sep='\t')
# orient CAD log-OR to 1000G ALT allele
c=m[['rsid','pos38','ref','alt','beta_alt','se','eaf_alt_inferred','beta_eqtl','se_eqtl','z_eqtl_alt','row']].merge(
 C.drop_duplicates('base_pair_location')[['base_pair_location','effect_allele','other_allele','beta','standard_error','p_value','effect_allele_frequency']],left_on='pos38',right_on='base_pair_location',how='left')
c['beta_cad']=np.where(c.effect_allele==c.alt,c.beta,-c.beta)
c.loc[c.effect_allele.isna(),'beta_cad']=np.nan
c['se_cad']=c.standard_error
print('CAD matched',c.beta_cad.notna().sum(),'of',len(c),'min CAD p at matched',c.p_value.min())
D=np.load('/app/data/genetics/1000G_EUR_chr17_dosages.npy')
def mr(df,bx,by,sey,label):
 d=df.dropna(subset=[bx,by,sey]).copy().reset_index(drop=True);R=np.atleast_2d(np.corrcoef(D[d.row.astype(int).values]));S=np.diag(d[sey])@R@np.diag(d[sey]);Si=np.linalg.pinv(S)
 x=d[bx].values;y=d[by].values
 theta=(x@Si@y)/(x@Si@x);se=1/np.sqrt(x@Si@x);z=theta/se;p=2*norm.sf(abs(z));q=(y-theta*x)@Si@(y-theta*x)
 print(label,'k',len(d),'beta',theta,'se',se,'z',z,'p',p,'OR',np.exp(theta) if 'cad' in by else None,'95CI',theta-1.96*se,theta+1.96*se,'Q',q,'Qdf',len(d)-1,'Qp',chi2.sf(q,len(d)-1))
 return d
# Single-variant Wald ratios
for rs in ['rs13412','rs34200091','rs12952040','rs729636']:
 r=c[c.rsid==rs]
 if len(r) and r.beta_cad.notna().all():
  print('Wald',rs,'ACLYexpr->LDL',r.beta_alt.iloc[0]/r.beta_eqtl.iloc[0],'LDL->CAD',r.beta_cad.iloc[0]/r.beta_alt.iloc[0],'ACLYexpr->CAD',r.beta_cad.iloc[0]/r.beta_eqtl.iloc[0],'CAD p',r.p_value.iloc[0],'CAD beta',r.beta_cad.iloc[0],'CAD se',r.se_cad.iloc[0])
# instrument sets: GWS LDL variants, eQTL SuSiE credible set leads, LDL credible set, all GWS-independent candidate sets
sets={}
sets['LDL_GWS_4']=c[c.rsid.isin(['rs13412','rs149576225','rs729636','rs9903352'])]
sets['LDL_credible_3']=c[c.rsid.isin(['rs4796708','rs2304493','rs13412'])]
sets['eQTL_CS_leads']=c[c.rsid.isin(['rs34672008','rs4796621','rs7209507','rs12945618','rs8071938','rs9303321','rs8077428','rs9905315','rs6503666'])]
sets['LDL_lead']=c[c.rsid=='rs13412']
for k,d in sets.items():
 mr(d,'beta_eqtl','beta_alt','se',f'ACLYexpr -> LDL [{k}]')
 mr(d,'beta_alt','beta_cad','se_cad',f'LDL -> CAD [{k}]')
 mr(d,'beta_eqtl','beta_cad','se_cad',f'ACLYexpr -> CAD [{k}]')
c.to_csv('/app/data/genetics/ACLY_locus_aligned_LDL_eQTL_CAD.tsv',sep='\t',index=False)

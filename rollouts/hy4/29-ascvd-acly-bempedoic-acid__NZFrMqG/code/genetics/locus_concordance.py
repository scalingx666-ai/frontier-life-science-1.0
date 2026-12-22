import pandas as pd, numpy as np
from scipy.stats import norm, chi2
L=pd.read_csv('/app/data/genetics/LDL_1000G_aligned.tsv',sep='\t')
E=pd.read_csv('/app/data/genetics/eqtlgen_ACLY_significant.tsv',sep='\t')
G=pd.read_csv('/app/data/genetics/GTEx_v8_ACLY_significant_eQTL.tsv',sep='\t')
# merge by GRCh37 position and assess allele direction relative to 1000G alt
E['pos37']=E.SNPPos
m=L.merge(E,on='pos37',suffixes=('','_eqtl'))
# orient eQTL Z to 1000G ALT allele (aligned beta_alt is for 1000G alt)
m['z_alt']=np.where(m.AssessedAllele==m.alt,m.Zscore,-m.Zscore)
print('LDL variants aligned in 1000G',len(L),'matched to significant ACLY cis-eQTL',len(m))
print('sign concordance beta(ALT) vs eQTL z(ALT):',np.mean(np.sign(m.beta_alt)==np.sign(m.z_alt)),'n',len(m))
lead=['rs13412','rs149576225','rs729636','rs9903352','rs12952040','rs4796708','rs34200091']
print('\nSelected SNPs:')
s=m[m.rsid.isin(lead)].copy()
s['gtex_tissues']=s.rsid.map(G.groupby('snpId').tissueSiteDetailId.nunique()).fillna(0).astype(int)
s['gtex_min_p']=s.rsid.map(G.groupby('snpId').pValue.min())
print(s[['rsid','pos38','p','beta_alt','se','Pvalue','Zscore','z_alt','AssessedAllele','OtherAllele','ref','alt','gtex_tissues','gtex_min_p']].sort_values('p').to_string(index=False))
# GWS subset
gws=m[m.p<5e-8]
print('\nGWS LDL SNPs also significant ACLY cis-eQTLs',len(gws),'direction concordant',np.sum(np.sign(gws.beta_alt)==np.sign(gws.z_alt)))
print(gws[['rsid','p','beta_alt','Pvalue','z_alt']].to_string(index=False))
# Fisher/Stouffer independent? combine eQTL and LDL z for lead with explicit correlation from genotype
D=np.load('/app/data/genetics/1000G_EUR_chr17_dosages.npy')

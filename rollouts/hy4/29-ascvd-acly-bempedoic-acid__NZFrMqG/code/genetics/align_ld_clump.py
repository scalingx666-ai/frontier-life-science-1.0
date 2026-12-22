import pandas as pd, numpy as np
from pyliftover import LiftOver
from scipy.stats import norm
lo=LiftOver('/app/data/ref/GRCh38_to_GRCh37.chain.gz')
g=pd.read_csv('/app/data/genetics/LDL_GLGC_chr17_41-43Mb.tsv',sep='\t')
g=g[(g.base_pair_location>=41766916)&(g.base_pair_location<=42030551)].copy()
def lift(pos):
 x=lo.convert_coordinate('chr17',int(pos)-1)
 return int(x[0][1])+1 if x and x[0][0]=='17' else np.nan
g['pos37']=g.base_pair_location.map(lift)
ref=pd.read_csv('/app/data/genetics/1000G_EUR_chr17_39.9-40.2Mb_variants.tsv',sep='\t')
D=np.load('/app/data/genetics/1000G_EUR_chr17_dosages.npy')
lookup={(r.pos37,r.ref,r.alt):i for i,r in enumerate(ref.itertuples())}
rows=[]
for r in g.itertuples():
 pair=sorted([r.effect_allele,r.other_allele]); rp=sorted([lookup_key[1],lookup_key[2]]) if False else None
 k=(r.pos37,*pair)
 # lookup can have ref/alt in either lexical order; find either directory
 hits=[((p,a,b),i) for (p,a,b),i in lookup.items() if p==r.pos37 and {a,b}==set(pair)]
 if len(hits)!=1: continue
 (p,a,b),i=hits[0]
 beta=r.beta; eaf=r.effect_allele_frequency
 if r.effect_allele!=b: # effect is 1000G REF; flip to 1000G ALT dosage
  beta=-beta; eaf=1-eaf
 z=beta/r.standard_error
 rows.append((r.base_pair_location,r.pos37,r.effect_allele,r.other_allele,r.beta,r.standard_error,r.effect_allele_frequency,r.p_value,r.variant_id,r.rsid,beta,eaf,r.n,i,a,b))
a=pd.DataFrame(rows,columns=['pos38','pos37','ea','oa','beta_gwas','se','eaf_gwas','p','variant_id','rsid','beta_alt','eaf_alt_inferred','N','row','ref','alt'])
a.to_csv('/app/data/genetics/LDL_1000G_aligned.tsv',sep='\t',index=False)
print('aligned',len(a),'of',len(g))
# LD clump variants with p<=5e-8, r2<0.2, prefer lowest p
cand=a[a.p<=5e-8].sort_values('p').reset_index(drop=True)
sel=[]
for i,r in cand.iterrows():
 if any(np.corrcoef(D[r.row],D[a.loc[j,'row']])[0,1]**2>0.2 for j in sel): continue
 sel.append(i)
print('GWS candidates',len(cand),'independent (r2<0.2)',len(sel))
print(cand.loc[sel].to_string(index=False))
# same with p<1e-5
cand2=a[a.p<=1e-5].sort_values('p').reset_index(drop=True); sel2=[]
for i,r in cand2.iterrows():
 if any(np.corrcoef(D[r.row],D[cand2.loc[j,'row']])[0,1]**2>0.05 for j in sel2): continue
 sel2.append(i)
print('\nsuggestive p<1e-5',len(cand2),'independent (r2<0.05)',len(sel2))
print(cand2.loc[sel2][['pos38','rsid','p','beta_alt','se','eaf_alt_inferred']].to_string(index=False))
cand2.loc[sel2].to_csv('/app/data/genetics/LDL_independent_instruments.tsv',sep='\t',index=False)

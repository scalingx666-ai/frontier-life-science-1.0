"""Harmonize IL4R cis-eQTL and asthma GWAS summary stats; run ABF colocalization."""
import pandas as pd, numpy as np
from scipy.stats import norm, chi2
T='/app/analysis/tables/'
IL4R='ENSG00000077238'

def load_eqtl(name):
    d=pd.read_csv(T+name+'.chr16.tsv',sep='\t',low_memory=False)
    d=d[(d.molecular_trait_id==IL4R)&(d.type=='SNP')].copy()
    for c in ['position','pvalue','beta','se','maf']: d[c]=pd.to_numeric(d[c],errors='coerce')
    d=d.dropna(subset=['pvalue','beta','se'])
    # collapse duplicated rsid rows
    d=d.drop_duplicates(subset=['position','ref','alt'])
    d=d[['position','ref','alt','rsid','pvalue','beta','se','maf']].rename(columns={'position':'pos','pvalue':'p','beta':'b','se':'se'})
    d['EA']=d['alt']; d['OA']=d['ref']
    return d, d.attrs

def load_gwas(name):
    d=pd.read_csv(T+name+'.chr16.tsv',sep='\t',low_memory=False)
    d=d.rename(columns={'base_pair_location':'pos','effect_allele':'EA','other_allele':'OA','rsid':'rsid'})
    for c in ['pos','p_value']: d[c]=pd.to_numeric(d[c],errors='coerce')
    d=d.dropna(subset=['pos','p_value'])
    d=d[(d.p_value>0)&d.p_value.notna()]
    if 'beta' in d:
        d['b']=pd.to_numeric(d.beta,errors='coerce'); d['se']=pd.to_numeric(d.standard_error,errors='coerce')
    else:
        d['b']=np.log(pd.to_numeric(d.odds_ratio,errors='coerce'))
        z=norm.isf(d.p_value/2)
        d['se']=np.abs(d.b)/z
    d=d.dropna(subset=['b','se']); d=d[d.se>0]
    d['p']=d.p_value
    d=d.drop_duplicates(subset=['pos','EA','OA'])
    d['maf']=np.minimum(pd.to_numeric(d.effect_allele_frequency,errors='coerce'),1-pd.to_numeric(d.effect_allele_frequency,errors='coerce'))
    return d[['pos','EA','OA','rsid','p','b','se','maf']]

def harmonize(e,g):
    e=e.copy(); g=g.copy()
    e['key']=e.pos.astype(int).astype(str)+'_'+e.EA+'_'+e.OA
    g['key']=g.pos.astype(int).astype(str)+'_'+g.EA+'_'+g.OA
    m=e.merge(g,on='key',suffixes=('_e','_g'))
    # flipped alleles
    ef=e.copy(); ef['key']=ef.pos.astype(int).astype(str)+'_'+ef.OA+'_'+ef.EA; ef['b']=-ef.b
    m2=ef.merge(g,on='key',suffixes=('_e','_g'))
    out=pd.concat([m.assign(flip=False),m2.assign(flip=True)],ignore_index=True)
    out['pos']=out['pos_e']
    # remove palindromic SNPs (ambiguous strand)
    pal=lambda a,b: (a=='A' and b=='T') or (a=='T' and b=='A') or (a=='C' and b=='G') or (a=='G' and b=='C')
    out=out[[not pal(r.EA_e,r.OA_e) for r in out.itertuples()]]
    # allele frequency concordance (both are effect-allele frequencies after harmonization)
    out=out.dropna(subset=['maf_e','maf_g'])
    return out

def abf(d, W):
    V=d.se.values**2; z=d.b.values/d.se.values
    r=W**2/(V+W**2)
    return np.sqrt(1-r)*np.exp(z**2*r/2)

def coloc(d, W1=0.15, W2=0.2, p1=1e-4,p2=1e-4,p12=1e-5):
    a1=abf(d.rename(columns={'b_e':'b','se_e':'se'}),W1)
    a2=abf(d.rename(columns={'b_g':'b','se_g':'se'}),W2)
    # protect against overflow
    a1=np.minimum(a1,1e300); a2=np.minimum(a2,1e300)
    S1=np.sum(a1); S2=np.sum(a2); S12=np.sum(a1*a2)
    terms=np.array([1, p1*S1, p2*S2, p1*p2*(S1*S2-S12), p12*S12])
    denom=terms.sum()
    return terms/denom, (a1,a2)

if __name__=='__main__':
    gwas={n:load_gwas(n) for n in ['asthma_GBMI','asthma_MVP']}
    eqtls={n:load_eqtl(n)[0] for n in ['eqtl_Th2','eqtl_GTEx_blood','eqtl_GTEx_lung','eqtl_CD4_BLUEPRINT']}
    print('N variants:', {k:len(v) for k,v in eqtls.items()}, {k:len(v) for k,v in gwas.items()})
    rec=[]
    for en,e in eqtls.items():
        for gn,g in gwas.items():
            d=harmonize(e,g)
            for lo,hi,label in [(27313462-100000,27365558+100000,'gene+-100kb'),(27000000,28000000,'1Mb'),(26200000,28500000,'full_cis')]:
                w=d[(d.pos>=lo)&(d.pos<=hi)]
                pp,_=coloc(w)
                rec.append(dict(eqtl=en,gwas=gn,window=label,n=len(w),H0=pp[0],H1=pp[1],H2=pp[2],H3=pp[3],H4=pp[4]))
            d.to_csv(f'/app/analysis/tables/harmonized_{en}_{gn}.tsv',sep='\t',index=False)
    r=pd.DataFrame(rec)
    r.to_csv('/app/analysis/tables/coloc_ABF.tsv',sep='\t',index=False)
    pd.set_option('display.width',200)
    print(r.to_string(index=False,float_format=lambda x:f'{x:.4g}'))
    # lead variants and their LD-free local comparison
    for en,e in eqtls.items():
        print('\n',en,'lead',e.nsmallest(3,'p')[['pos','EA','OA','rsid','p','b','se','maf']].to_string(index=False))

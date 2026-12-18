import pandas as pd, numpy as np, pickle, glob
from scipy.special import logsumexp
fin=pd.read_csv('tables/finngen_R10_psoriasis_TYK2region.tsv',sep='\t')
fin['key']=fin.chrom.astype(str)+":"+fin.pos.astype(str)+":"+fin.ref+":"+fin.alt
LD=pickle.load(open('work/finngen_1000G_EUR_LD.pkl','rb'))
ldkeys=set(LD['keys'])
def abf(beta,se,W):
    V=se**2
    return 0.5*np.log(V/(V+W)) + beta**2*W/(2*V*(V+W))
def run(ov,label,W1=0.2**2,W2=0.5**2,p1=1e-4,p2=1e-4,p12=1e-5):
    a=abf(ov.beta_gwas.values,ov.sebeta.values,W1)
    b=abf(ov.beta_eqtl.values,ov["se"].values,W2)
    S1=logsumexp(a); S2=logsumexp(b); S12=logsumexp(a+b); S3=S1+S2
    lpr=np.log([1,p1,p2,p1*p2,p12])   # H0, H1, H2, H3, H4 (relative BF per configuration)
    # normalized per-SNP BF for H1/H2 (uniform prior over SNPs), H3 product, H4 joint
    ldens=np.array([0, S1-np.log(len(a)), S2-np.log(len(b)),
                    S3-2*np.log(len(a)), S12-np.log(len(a))])+lpr
    pp=np.exp(ldens-logsumexp(ldens))
    return dict(label=label,n=len(a),W1=W1**.5,W2=W2**.5,PP_H0=pp[0],PP_H1=pp[1],PP_H2=pp[2],PP_H3=pp[3],PP_H4=pp[4],
                top_shared=ov.key.iloc[np.argmax(a+b)], top_shared_post=np.exp(a+b-logsumexp(a+b))[np.argmax(a+b)])
res=[]
for f in sorted(glob.glob('tables/eqtl/*_TYK2.tsv')):
    qtd=f.split('/')[-1].split('_')[0]
    e=pd.read_csv(f,sep='\t')
    e['key']='19:'+e.position.astype(str)+':'+e.ref+':'+e.alt
    e=e.drop_duplicates('key')
    ov=e.merge(fin[['key','rsids','pval','beta','sebeta','af_alt']],on='key',suffixes=('_eqtl','_gwas'))
    for W2 in [0.3**2,0.5**2,1.0**2]:
        res.append(run(ov,qtd,W2=W2))
r=pd.DataFrame(res); r.to_csv('tables/coloc_results.tsv',sep='\t',index=False)
print(r.to_string(index=False,float_format=lambda x: f'{x:.4g}'))
print('\n=== directional check at top GWAS variant rs35251378 (Lepik blood) ===')
e=pd.read_csv('tables/eqtl/QTD000373_TYK2.tsv',sep='\t'); e['key']='19:'+e.position.astype(str)+':'+e.ref+':'+e.alt
ov=e.merge(fin[['key','rsids','pval','beta','sebeta','af_alt']],on='key',suffixes=('_eqtl','_gwas'))
print(ov[ov.rsids=='rs35251378'][['rsids','key','pvalue','beta_eqtl','se','pval','beta_gwas','af_alt']].to_string(index=False))
for rs in ['rs34536443','rs12720356','rs2304256','rs280497','rs11085727']:
    z=ov[ov.rsids==rs]
    if len(z): print(rs,z[['key','pvalue','beta_eqtl','se','pval','beta_gwas']].to_string(index=False))

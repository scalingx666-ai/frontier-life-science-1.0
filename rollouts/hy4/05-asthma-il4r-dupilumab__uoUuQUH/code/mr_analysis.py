"""cis-eQTL Mendelian randomization for IL4R expression -> asthma, with LD clumping and controls."""
import numpy as np, pandas as pd
from scipy.stats import chi2, norm
from locus_analysis import load_gwas, harmonize
from r8_coloc import eqtls
from susie_finemap import idx_of, R, maf
T='/app/analysis/tables/'
gwas={n:load_gwas(n) for n in ['asthma_GBMI','asthma_MVP']}

def clump(d, p_thresh=5e-8, r2_thresh=0.1):
    c=d[(d.p_e<p_thresh)&(d.pos>=27200000)&(d.pos<=27600000)].copy()
    c['ldi']=[idx_of.get(f'{int(p)}_{ea}_{oa}', idx_of.get(f'{int(p)}_{oa}_{ea}')) for p,ea,oa in zip(c.pos,c.EA_e,c.OA_e)]
    c=c[c.ldi.notna()].copy(); c['ldi']=c.ldi.astype(int)
    c=c[maf[c.ldi.values]>=0.01]
    c['mafdiff']=(c.maf_e-c.maf_g).abs(); c=c[c.mafdiff<0.10]
    c=c.sort_values('p_e')
    keep=[]
    for r in c.itertuples():
        if all(R[r.ldi,j]**2<r2_thresh for j in keep): keep.append(r.ldi)
    return c[c.ldi.isin(keep)].copy()

def mr(d, label):
    x=d.b_e.values; y=d.b_g.values; sx=d.se_e.values; sy=d.se_g.values
    # orient all instruments to expression-increasing allele
    s=np.sign(x); x=x*s; y=y*s
    theta=y/x; se=sy/np.abs(x)
    w=1/se**2
    beta=float((w*theta).sum()/w.sum()); se_beta=float(np.sqrt(1/w.sum()))
    z=beta/se_beta; p=2*norm.sf(abs(z))
    Q=float((w*(theta-beta)**2).sum()); pQ=chi2.sf(Q,len(d)-1) if len(d)>1 else np.nan
    # MR Egger (weighted regression of outcome on exposure, with intercept)
    egger=(np.nan,np.nan,np.nan)
    if len(d)>=3:
        W=np.diag(1/sy**2); X=np.column_stack([np.ones(len(x)),x])
        V=np.linalg.inv(X.T@W@X); coef=V@X.T@W@y
        resid=y-X@coef; sigma2=(resid**2/sy**2).sum()/(len(x)-2)
        se_slope=np.sqrt(V[1,1]*sigma2); egger=(coef[0],coef[1],2*norm.sf(abs(coef[1]/se_slope)))
    # Steiger: variance explained in exposure (standardized) vs outcome
    af=d.maf_e.values
    r2x=2*af*(1-af)*x**2
    r2y=2*af*(1-af)*y**2
    loo=[]
    for i in range(len(d)):
        m=np.arange(len(d))!=i
        b=(w[m]*theta[m]).sum()/w[m].sum()
        loo.append(b)
    print(f'\n=== MR {label}: {len(d)} independent instruments ===')
    print(d[['pos','rsid_e','EA_e','OA_e','p_e','b_e','se_e','b_g','se_g','p_g']].to_string(index=False,float_format=lambda v:f'{v:.4g}'))
    print(f'IVW beta(log-odds asthma per unit IL4R expression) = {beta:.4f} +/- {se_beta:.4f}, OR={np.exp(beta):.3f}, z={z:.2f}, p={p:.3g}')
    print(f'Cochran Q={Q:.2f} (df {len(d)-1}), p_het={pQ:.3g}')
    print(f'MR-Egger intercept={egger[0]:.4g}, slope={egger[1]:.4g}, p={egger[2]:.3g}')
    print(f'Wald ratios:',np.round(theta,4).tolist())
    print(f'Leave-one-out IVW:',np.round(loo,4))
    print(f'Steiger mean R2 exposure={r2x.mean():.4g}, outcome={r2y.mean():.4g}; exposure>outcome in {int((r2x>r2y).sum())}/{len(d)} instruments')
    return dict(label=label,n=len(d),beta=beta,se=se_beta,OR=float(np.exp(beta)),p=p,Q=Q,p_het=pQ,egger_intercept=egger[0],egger_slope=egger[1],loo=loo)

if __name__=='__main__':
    out=[]
    for en,e in eqtls.items():
        for gn,g in gwas.items():
            d=harmonize(e,g)
            c=clump(d)
            print(f'\n##### {en} x {gn}: harmonized {len(d)}, eQTL p<5e-8+LD-clumped {len(c)}')
            if len(c)==0: continue
            out.append(mr(c,f'{en} -> {gn}'))
    pd.DataFrame([{k:v for k,v in o.items() if k!='loo'} for o in out]).to_csv(T+'mr_summary.tsv',sep='\t',index=False)

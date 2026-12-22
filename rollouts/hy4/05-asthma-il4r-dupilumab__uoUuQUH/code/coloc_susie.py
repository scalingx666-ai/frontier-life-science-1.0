"""LD-aware colocalization: SuSiE-RSS credible sets and PIP overlap for IL4R eQTLs vs asthma GWAS."""
import numpy as np, pandas as pd, pysusie, coloc, json
from scipy.stats import norm
from locus_analysis import load_gwas, harmonize, abf
from r8_coloc import eqtls, load_r8
from susie_finemap import R, idx_of, maf, pos, key, prep, fit
T='/app/analysis/tables/'
N_EQTL={'eqtl_r8_GTEx10_blood':800,'eqtl_r8_GTEx10_lung':601,'eqtl_r8_Th2':89,
        'eqtl_r8_CD4_BLUEPRINT':167,'eqtl_r8_Th1':82}
N_GWAS={'asthma_GBMI':1/(1/121940+1/1254131),'asthma_MVP':1/(1/36823+1/398278)}
gwas={n:load_gwas(n).assign(z=lambda d:d.b/d.se) for n in N_GWAS}
# common SNP universe = 1000G EUR LD SNPs with GWAS z for both outcomes and MAF>=0.01
base=prep(gwas['asthma_GBMI'],'z')
common=set(base.key)
for gn in gwas:
    common &= set(prep(gwas[gn],'z').key)
print('common SNP universe',len(common))
univ=base[base.key.isin(common)].copy()
li=univ.ldi.values.astype(int)
RR=R[np.ix_(li,li)].astype(float); RR=(RR+RR.T)/2+0.01*np.eye(len(li))
kmap={k:i for i,k in enumerate(univ.key.values)}
def zvec(df, zcol='z'):
    d=df.copy(); out=np.full(len(univ),np.nan)
    for r in d.itertuples():
        k=f'{int(r.pos)}_{r.EA}_{r.OA}'; kf=f'{int(r.pos)}_{r.OA}_{r.EA}'
        if k in kmap: out[kmap[k]]=getattr(r,zcol)
        elif kf in kmap: out[kmap[kf]]=-getattr(r,zcol)
    return out
ZG={n:zvec(d) for n,d in gwas.items()}
res=[]
for en,e in eqtls.items():
    d=e.copy(); d['z']=d.b/d.se
    ze=zvec(d,'z')
    ok=np.isfinite(ze)
    # SuSiE-RSS requires complete z; restrict to SNPs with eQTL z, then fill missing GWAS z with 0 as sensitivity
    m=ok & np.isfinite(ZG['asthma_GBMI']) & np.isfinite(ZG['asthma_MVP'])
    print(en,'usable SNPs',m.sum(),flush=True)
    zz=ze[m]; idx=np.where(m)[0]; Rm=RR[np.ix_(idx,idx)]
    f=pysusie.susie_rss(z=zz,R=Rm,n=N_EQTL[en],L=10,estimate_residual_variance=False)
    pip=np.asarray(pysusie.susie_get_pip(f))
    cs=pysusie.susie_get_cs(f,coverage=0.95,Xcorr=Rm)
    if cs is None or cs.get('cs') is None: cs={'cs':[],'purity':{}}
    cs['cs']=list(cs['cs'])
    for gn in N_GWAS:
        zg=ZG[gn][m]
        fg=pysusie.susie_rss(z=zg,R=Rm,n=N_GWAS[gn],L=10,estimate_residual_variance=False)
        pipg=np.asarray(pysusie.susie_get_pip(fg))
        csg=pysusie.susie_get_cs(fg,coverage=0.95,Xcorr=Rm)
        if csg is None or csg.get('cs') is None: csg={'cs':[],'purity':{}}
        csg['cs']=list(csg['cs'])
        shared=float(np.sum(np.minimum(pip,pipg)))
        dot=float(np.dot(pip,pipg))
        # coloc ABF within each pair of credible sets (coloc.susie-like)
        best=(0,None,None)
        for ce in cs['cs']:
            for cg in csg['cs']:
                ii=np.unique(np.concatenate([ce,cg])).astype(int)
                sub_e=pd.DataFrame({'b':zz[ii],'se':np.ones(len(ii))}) # z-scale
                sub_g=pd.DataFrame({'b':zg[ii],'se':np.ones(len(ii))})
                l1=np.log(abf(sub_e,np.sqrt(50/N_EQTL[en])))
                l2=np.log(abf(sub_g,np.sqrt(50/N_GWAS[gn])))
                pp=list(coloc.coloc(l1,l2))
                if pp[4]>best[0]: best=(pp[4],len(ce),len(cg))
        # PIP of GWAS at eQTL credible-set SNPs, and vice versa
        ecs=np.unique(np.concatenate(cs['cs'])).astype(int) if len(cs['cs']) else np.array([],int)
        gcs=np.unique(np.concatenate(csg['cs'])).astype(int) if len(csg['cs']) else np.array([],int)
        print(f'  {gn}: eQTL CS={len(cs["cs"])} (sizes {[len(c) for c in cs["cs"]]}), GWAS CS={len(csg["cs"])} (sizes {[len(c) for c in csg["cs"]]})')
        print(f'  sum min(PIPe,PIPg)={shared:.4f}, dot={dot:.4f}, max pair-H4={best[0]:.4f}, eQTL PIP at GWAS CS={pip[gcs].sum():.4f}, GWAS PIP at eQTL CS={pipg[ecs].sum():.4f}',flush=True)
        res.append(dict(eqtl=en,gwas=gn,n_snp=int(m.sum()),n_eqtl_cs=len(cs['cs']),n_gwas_cs=len(csg['cs']),
                        sum_min_pip=shared,pip_dot=dot,max_pair_H4=best[0],gwas_pip_at_eqtl_cs=float(pipg[ecs].sum()),eqtl_pip_at_gwas_cs=float(pip[gcs].sum())))
pd.DataFrame(res).to_csv(T+'coloc_susie_summary.tsv',sep='\t',index=False)
print(pd.DataFrame(res).to_string(index=False))

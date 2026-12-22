"""LD-aware fine-mapping of IL4R-locus summary stats with SuSiE-RSS (pysusie)."""
import numpy as np, pandas as pd, pysusie, json, time
T='/app/analysis/tables/'
ld=np.load(T+'1000G_EUR_IL4R_region.npz'); pos=ld['pos']; ref=ld['ref']; alt=ld['alt']; G=ld['G']
R=np.load(T+'1000G_EUR_LD_clean.npy')
maf=np.minimum(G.mean(1)/2,1-G.mean(1)/2)
key=np.array([f'{p}_{r}_{a}' for p,r,a in zip(pos,ref,alt)])
idx_of={k:i for i,k in enumerate(key)}

def prep(df, zcol, eacol='EA', oacol='OA'):
    d=df.copy()
    d['pos']=pd.to_numeric(d.pos,errors='coerce')
    ks=d.pos.astype('Int64').astype(str)+'_'+d[eacol].astype(str)+'_'+d[oacol].astype(str)
    kflip=d.pos.astype('Int64').astype(str)+'_'+d[oacol].astype(str)+'_'+d[eacol].astype(str)
    out=[]
    for (i,r),k,kf in zip(d.iterrows(),ks,kflip):
        if k in idx_of: out.append((idx_of[k],r[zcol],r[eacol],r[oacol],k))
        elif kf in idx_of: out.append((idx_of[kf],-r[zcol],r[eacol],r[oacol],kf))
    o=pd.DataFrame(out,columns=['ldi','z','EA','OA','key'])
    o=o.drop_duplicates('ldi')
    o['pos']=pos[o.ldi.values]; o['maf']=maf[o.ldi.values]
    o=o[(o.maf>=0.01)&(o.pos>=27200000)&(o.pos<=27600000)]
    return o

def fit(o,n,L=10,prior_variance=50):
    i=o.ldi.values.astype(int)
    rr=R[np.ix_(i,i)].astype(float)
    rr=(rr+rr.T)/2; rr+=0.01*np.eye(len(i))
    t=time.time()
    f=pysusie.susie_rss(z=o.z.values.astype(float),R=rr,n=n,L=L,prior_variance=prior_variance,
                        estimate_residual_variance=False)
    pip=np.asarray(pysusie.susie_get_pip(f))
    print('fit n',n,'p',len(i),'iters',pysusie.susie_get_niter(f),'secs',round(time.time()-t,1),
          'max PIP',round(float(pip.max()),3),'n PIP>0.1',int((pip>0.1).sum()),flush=True)
    return dict(pip=pip,fit=f,idx=i,rr=rr)

if __name__=='__main__':
    from locus_analysis import load_gwas
    out={}
    for gn,n_eff in [('asthma_GBMI',1/(1/121940+1/1254131)),('asthma_MVP',1/(1/36823+1/398278))]:
        g=load_gwas(gn); g['z']=g.b/g.se
        o=prep(g,'z'); print(gn,'n_eff',n_eff,'snps',len(o),flush=True)
        f=fit(o,n_eff)
        cs=pysusie.susie_get_cs(f['fit'],coverage=0.95,Xcorr=f['rr'])
        print('credible sets',cs if not hasattr(cs,'keys') else list(cs.keys()))
        out[gn]=dict(pos=pos[f['idx']].tolist(),key=key[f['idx']].tolist(),z=o.z.tolist(),pip=f['pip'].tolist(),n_eff=n_eff)
    json.dump(out,open(T+'susie_gwas.json','w'))

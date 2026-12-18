import numpy as np,pandas as pd,pickle
from scipy.special import logsumexp
from scipy.stats import chi2
LD=pickle.load(open('work/finngen_1000G_EUR_LD.pkl','rb'))
fin=pd.read_csv('tables/finngen_R10_psoriasis_TYK2region.tsv',sep='\t')
fin['key']=fin.chrom.astype(str)+":"+fin.pos.astype(str)+":"+fin.ref+":"+fin.alt
fin=fin.set_index('key')
keys=LD['keys']; R=LD['R']; G=LD['G']
ok=np.array([G[i].std()>0 and G[i].mean()/2>0.005 for i in range(len(keys))])
print('input',len(keys),'kept',ok.sum())
keys=[k for k,o in zip(keys,ok) if o]; R=R[np.ix_(ok,ok)]; G=G[ok]
assert np.isfinite(R).all(),'NaN LD remains'
f=fin.loc[keys]
z=(f.beta/f.sebeta).values; rs=f.rsids.values; pos=f.pos.values
R=0.95*R+0.05*np.eye(len(keys))
p=len(keys); grid=np.logspace(-2,1.5,30)
def ser(zr):
    lb=np.array([0.5*np.log(1/(1+W))+0.5*zr**2*W/(1+W) for W in grid])
    k=np.argmax(logsumexp(lb,axis=1)-np.log(p))
    W=grid[k]; l=lb[k]; a=np.exp(l-logsumexp(l)); b=a*(W*zr/(1+W))
    return a,b,W
def susie(z,Leff=6,iters=500):
    A=np.zeros((Leff,p)); B=np.zeros((Leff,p)); Ws=np.zeros(Leff)
    for it in range(iters):
        old=B.copy()
        for l in range(Leff):
            zr=z-R@B.sum(axis=0)+R@B[l]
            A[l],B[l],Ws[l]=ser(zr)
        if np.max(np.abs(B-old))<1e-8: break
    return A,B,Ws,1-np.prod(1-A,axis=0),it
A,B,Ws,pip,it=susie(z)
print('SuSiE iterations',it,'effect prior variances',Ws.round(3))
res=pd.DataFrame(dict(key=keys,rsid=rs,pos=pos,beta=f.beta.values,se=f.sebeta.values,p=f.pval.values,z=z,pip=pip))
for l in range(A.shape[0]): res[f'alpha_L{l+1}']=A[l]
res.to_csv('tables/finemapping_susie_rss.tsv',sep='\t',index=False)
print('\nTop PIPs:');print(res.sort_values('pip',ascending=False).head(15).to_string(index=False,float_format=lambda x:f'{x:.3g}'))
print('\n95% credible sets:')
for l in range(A.shape[0]):
    if logsumexp(A[l])<1e-20:continue
    o=np.argsort(-A[l]);cum=np.cumsum(A[l,o]);n=np.searchsorted(cum,0.95)+1
    print(f' L{l+1} size {n} cumPIP {cum[n-1]:.3f} priorVar {Ws[l]:.3f}',[(res.key.iloc[i],res.rsid.iloc[i],round(float(res.pip.iloc[i]),3)) for i in o[:n]])
def cond(z,R,sel):
    a=R[:,sel]; Rss=R[np.ix_(sel,sel)]
    coeff=np.linalg.solve(Rss,z[sel])
    v=np.diag(a@np.linalg.solve(Rss,a.T))
    return (z-a@coeff)/np.sqrt(np.maximum(1-v,1e-6))
print('\nConditional analysis (COJO-lite, EUR LD):')
sel=[int(np.argmin(f.pval.values))]
for step in range(4):
    zc=cond(z,R,sel); pv=chi2.sf(zc**2,1); pv[sel]=1
    j=int(np.argmin(pv))
    print(' step',step,'conditioned on',[(res.key.iloc[i],res.rsid.iloc[i]) for i in sel],'top residual',keys[j],rs[j],'z',round(zc[j],3),'p',f'{pv[j]:.3g}')
    if pv[j]>5e-8:break
    sel.append(j)
sel0=[int(np.argmin(f.pval.values))]; zc=cond(z,R,sel0); k=keys.index('19:10352442:G:C')
print('\nP1104A marginal z',round(z[k],3),'p',f.pval.iloc[k],'z conditional on',keys[sel0[0]],rs[sel0[0]],'=',round(zc[k],3),'p',f'{chi2.sf(zc[k]**2,1):.3g}')
print('r(P1104A, top SNP) in EUR LD =',round(R[k,sel0[0]],3))

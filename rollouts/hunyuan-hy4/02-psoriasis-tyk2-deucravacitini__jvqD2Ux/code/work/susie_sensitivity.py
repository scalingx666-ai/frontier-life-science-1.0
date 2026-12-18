exec(open('work/finemap.py').read().split("A,B,Ws,pip,it=susie(z)")[0])
def susie2(z,R,delta,Leff=6,grid=np.logspace(-2,1.5,30),iters=500):
    Rs=(1-delta)*R+delta*np.eye(len(keys)); p=len(z)
    def ser(zr):
        lb=np.array([0.5*np.log(1/(1+W))+0.5*zr**2*W/(1+W) for W in grid])
        k=np.argmax(logsumexp(lb,axis=1)-np.log(p)); W=grid[k]; l=lb[k]
        a=np.exp(l-logsumexp(l)); return a,a*(W*zr/(1+W))
    A=np.zeros((Leff,p));B=np.zeros((Leff,p))
    for it in range(iters):
        old=B.copy()
        for l in range(Leff):
            zr=z-Rs@B.sum(axis=0)+Rs@B[l]; A[l],B[l]=ser(zr)
        if np.max(np.abs(B-old))<1e-8:break
    return 1-np.prod(1-A,axis=0),A,it
k1=keys.index('19:10352442:G:C'); k2=keys.index('19:10359299:A:C'); k3=keys.index('19:10380329:C:G')
for delta in [0.02,0.05,0.1]:
    for L in [1,2,3,6]:
        pip,A,it=susie2(z,R,delta,L)
        cs=[]
        for l in range(L):
            o=np.argsort(-A[l]);cum=np.cumsum(A[l,o]);n=np.searchsorted(cum,0.95)+1
            purity=np.min([abs(R[o[i],o[j]]) for i in range(n) for j in range(i+1,n)]) if n>1 else 1
            if n<30 and purity>0.5: cs.append('L%d:%d:[%s]'%(l+1,n,','.join(f.rsids.values[o[q]] for q in range(n))))
        print(f'delta={delta} L={L} iters={it} PIP(P1104A)={pip[k1]:.4f} PIP(I684S)={pip[k2]:.4f} PIP(rs2304257)={pip[k3]:.4f} cleanCS={";".join(cs)}')

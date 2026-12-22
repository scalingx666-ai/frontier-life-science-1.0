import numpy as np
from scipy import stats

def corr_with_vector(Z, v):
    """Z: genes x samples, v: samples. Pearson r for each row."""
    A=np.asarray(Z,dtype=float); v=np.asarray(v,dtype=float)
    A=A-A.mean(1,keepdims=True); v=v-v.mean()
    num=A@v; den=np.sqrt((A*A).sum(1)*(v*v).sum())
    return num/np.where(den==0,np.nan,den)

def ols_adjusted_coeffs(Z, x, controls):
    """OLS of each row on x + intercept + controls (Frisch-Waugh); return beta_x, t, p."""
    A=np.asarray(Z,dtype=float); x=np.asarray(x,dtype=float)
    Dc=np.column_stack([np.ones(len(x))]+[np.asarray(c,dtype=float) for c in controls])
    Q,_=np.linalg.qr(Dc)
    xres=x-Q@(Q.T@x)
    den=(xres*xres).sum()
    Y=A-A@Q@Q.T
    beta=Y@xres/den
    resid=Y-np.outer(beta,xres)
    df=len(x)-Dc.shape[1]-1
    sigma2=(resid*resid).sum(1)/df
    t=beta/np.sqrt(sigma2/den)
    p=2*stats.t.sf(np.abs(t),df)
    return beta,t,p

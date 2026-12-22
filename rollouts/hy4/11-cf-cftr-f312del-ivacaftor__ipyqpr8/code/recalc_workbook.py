import numpy as np, pandas as pd, openpyxl
from scipy import stats
from scipy.optimize import curve_fit, least_squares
P='/app/data/raw/jci.insight.148841.sdd1.xlsx'
wb=openpyxl.load_workbook(P,data_only=False)
def nums(sheet,row,cols):
    ws=wb[sheet]
    return np.array([ws[f'{c}{row}'].value for c in cols],dtype=float)
def desc(x):
    x=np.asarray(x,dtype=float); x=x[~np.isnan(x)]
    return dict(n=len(x),mean=x.mean(),sd=x.std(ddof=1),sem=stats.sem(x))
def ttest(a,b):
    a=np.asarray(a,float); b=np.asarray(b,float)
    eq=stats.ttest_ind(a,b,equal_var=True)
    wel=stats.ttest_ind(a,b,equal_var=False)
    na,nb=len(a),len(b); sa,sb=a.std(ddof=1),b.std(ddof=1)
    sp=np.sqrt(((na-1)*sa**2+(nb-1)*sb**2)/(na+nb-2))
    d=(a.mean()-b.mean())/sp
    se=np.sqrt(sa**2/na+sb**2/nb)
    dfwel=(sa**2/na+sb**2/nb)**2/((sa**2/na)**2/(na-1)+(sb**2/nb)**2/(nb-1))
    tcrit=stats.t.ppf(.975,dfwel)
    diff=a.mean()-b.mean()
    return dict(equal_t=eq.statistic,equal_p=eq.pvalue,welch_t=wel.statistic,welch_p=wel.pvalue,welch_df=dfwel,diff=diff,diff_ci=(diff-tcrit*se,diff+tcrit*se),cohen_d=d,ratio=a.mean()/b.mean())
def anova(groups):
    F,p=stats.f_oneway(*groups)
    # Welch ANOVA
    k=len(groups); w=np.array([len(g)/g.var(ddof=1) for g in groups]); means=np.array([g.mean() for g in groups])
    wm=np.sum(w*means)/w.sum(); A=np.sum(w*(means-wm)**2)/(k-1)
    lam=np.sum((1-w/w.sum())**2/(np.array([len(g) for g in groups])-1))
    B=1+2*(k-2)/(k**2-1)*lam
    df2=(k**2-1)/(3*lam)
    pw=stats.f.sf(A/B,k-1,df2)
    return dict(F=F,p=p,welch_F=A/B,welch_p=pw,welch_df2=df2,kruskal_p=stats.kruskal(*groups).pvalue)
def fmt(d): return ' '.join(f'{k}={v:.6g}' if np.isscalar(v) else f'{k}={v}' for k,v in d.items())

out=[]
def say(s): print(s); out.append(s)

say('### Figure 2: individual-level mean ΔIsc (µA; 4 technical replicates/individual)')
# manually extract group columns
ws=wb['Source Data for Figure 2']
g2={'F312del/F508del':np.array([ws[f'B{r}'].value for r in [7,8,9]],float),
    'F508del/WT':np.array([ws[f'D{r}'].value for r in [7,8,9]],float),
    'WT/WT':np.array([ws[f'F{r}'].value for r in range(7,19)],float)}
for k,v in g2.items(): say(k+': '+fmt(desc(v)))
say('one-way ANOVA '+fmt(anova(list(g2.values()))))
for a,b in [('F312del/F508del','WT/WT'),('F312del/F508del','F508del/WT'),('F508del/WT','WT/WT')]:
    say(f'{a} vs {b}: '+fmt(ttest(g2[a],g2[b])))

say('\n### Figure 4: single-channel parameters (units as given in workbook headings; none declared for amplitude/MBD/IBI)')
s='Source Data for Figure 4'; cols='BCDEFGHI'
f4={}
for label,rw in [('amplitude',(6,7)),('Po',(15,16)),('MBD',(24,25)),('IBI',(33,34))]:
    wt=nums(s,rw[0],cols); fd=nums(s,rw[1],cols)
    wt=wt[~np.isnan(wt)]; fd=fd[~np.isnan(fd)]
    f4[label]=(wt,fd)
    say(f'{label} WT: '+fmt(desc(wt)))
    say(f'{label} F312del: '+fmt(desc(fd)))
    say(f'{label} WT vs F312del: '+fmt(ttest(wt,fd)))
# paired check relation
wt_po,fd_po=f4['Po']; wt_mbd,fd_mbd=f4['MBD']; wt_ibi,fd_ibi=f4['IBI']
say('Mean WT Po/(predicted from MBD/(MBD+IBI)): '+str((wt_po.mean(), (wt_mbd/(wt_mbd+wt_ibi)).mean())))
say('Mean F312del Po/(predicted from MBD/(MBD+IBI)): '+str((fd_po.mean(), (fd_mbd/(fd_mbd+fd_ibi)).mean())))

say('\n### Figure 5: F312del VX-770 dose response')
s='Source Data for Figure 5'; doses=['Control','10 nM','100 nM','1 uM','10 uM']; conc=[0,.01,.1,1,10]
f5={}
for label,rows in [('amplitude',[6,7,8,9,10]),('Po',[18,19,20,21,22])]:
    groups=[]
    say(label)
    for d,r in zip(doses,rows):
        x=nums(s,r,cols); x=x[~np.isnan(x)]; groups.append(x)
        say(' '+d+': '+fmt(desc(x)))
    say(' ANOVA '+fmt(anova(groups)))
    # linear trend on absolute values and log concentration excluding control; weighted/unweighted
    x=np.repeat(np.log10(conc[1:]),[len(g) for g in groups[1:]])
    y=np.concatenate(groups[1:])
    lr=stats.linregress(x,y)
    say(f' log10(concentration) trend slope={lr.slope:.6g}, intercept={lr.intercept:.6g}, p={lr.pvalue:.6g}, r2={lr.rvalue**2:.6g}')
    # vehicle vs each dose t tests and ratio CIs via delta method/log ratio
    for d,g in zip(doses[1:],groups[1:]):
        t=ttest(g,groups[0]); say(f' {d} vs Control '+fmt(t))
    f5[label]=groups

say('\n### Figure 6A: BandC/(BandB+BandC), Na/K-ATPase-normalized')
s='Source Data for Figure 6A'
g6a={'F312del':nums(s,6,'BCD'),'F508del':nums(s,7,'BCD'),'WT':nums(s,8,'BCD')}
for k,v in g6a.items(): say('HEK '+k+': '+fmt(desc(v)))
say('HEK ANOVA '+fmt(anova(list(g6a.values()))))
for a,b in [('F312del','WT'),('F312del','F508del'),('F508del','WT')]: say(f'HEK {a} vs {b}: '+fmt(ttest(g6a[a],g6a[b])))
g6b={'WT':nums(s,21,'BCD'),'F312del_C1':nums(s,22,'BCD'),'F312del_C2':nums(s,23,'BCD')}
for k,v in g6b.items(): say('CFBE '+k+': '+fmt(desc(v)))
say('CFBE ANOVA '+fmt(anova(list(g6b.values()))))
for a,b in [('WT','F312del_C1'),('WT','F312del_C2')]: say(f'CFBE {a} vs {b}: '+fmt(ttest(g6b[a],g6b[b])))

say('\n### Figure 6B: qRT-PCR Ct and expression-normalized CFTR function')
s='Source Data for Figure 6B'
ct={k:np.array([[wb[s][f'{c}{r}'].value for c in 'BCDE'] for r in rows],float) for k,rows in [('CFTR2',[4,5,6]),('CFTR5',[7,8,9]),('HPRT1',[10,11,12])]}
for k,v in ct.items(): say(k+' Ct mean='+str(v.mean())+' shape='+str(v.shape))
# Each column is one qPCR sample; 3 technical rows and 2 CFTR primer sets
ratios=[]
for t in ['CFTR2','CFTR5']:
    d=ct[t]-ct['HPRT1']
    say(t+' deltaCt mean='+str(d.mean())+' ; mean(2^-deltaCt)='+str(np.mean(2**(-d)))+' ; 2^-mean(deltaCt)='+str(2**(-d.mean())))
    ratios.append(2**(-d))
ratios=np.concatenate([ratios[0].ravel(),ratios[1].ravel()])
say('Relative CFTR/HPRT1 mRNA, mean of 24 2^-ΔCt values (both primer sets)='+str(ratios.mean())+' SD='+str(ratios.std(ddof=1))+' SEM='+str(stats.sem(ratios)))
cftr5=(2**(-(ct['CFTR5']-ct['HPRT1']))).ravel()
say('CFTR5-only relative mRNA: mean of 12 2^-ΔCt='+str(cftr5.mean())+' SD='+str(cftr5.std(ddof=1))+' SEM='+str(stats.sem(cftr5))+' ; 2^-meanΔCt='+str(2**(-(ct['CFTR5']-ct['HPRT1']).mean())))
# Function summary table raw values; recalculate % WT using factor from WT standard curve metadata
factor=242.61
ws=wb[s]
recs=[]
for variant,start,rows in [('F312del',57,range(57,69)),('F312del',70,range(70,74)),('F508del',75,range(75,78)),('F508del',79,range(79,83)),('WT',84,range(84,88))]:
    vals=np.array([ws[f'C{r}'].value for r in rows],float); vals=vals[~np.isnan(vals)]
    clone=ws[f'B{start}'].value
    qpcr=ws[f'E{start}'].value
    func=vals.mean()
    if not isinstance(qpcr,(int,float)):
        say(f'WT raw values: mean={func:.8g}, SD={vals.std(ddof=1):.8g}, SEM={stats.sem(vals):.8g}; qPCR field is calibration metadata: {qpcr}')
        continue
    predicted=qpcr*factor
    pct=100*func/predicted
    say(f'{variant} clone {clone}: n={len(vals)} meanIsc={func:.8g} qPCR={qpcr} predicted={predicted:.8g} %WT={pct:.8g}')
    recs.append((variant,clone,func,qpcr,predicted,pct))
wtvals=np.array([ws[f'C{r}'].value for r in range(84,88)],float)
say('WT raw Isc mean='+str(wtvals.mean())+' SD='+str(wtvals.std(ddof=1))+' SEM='+str(stats.sem(wtvals)))
# F312del clone 2 explicit Isc values from top of sheet
c2=np.array([ws[f'B{r}'].value for r in range(20,24)],float)
say('F312del_C2 top-panel Isc '+fmt(desc(c2))+' %WT via qPCR 0.79 = '+str(100*c2.mean()/(0.79*factor)))
# qPCR mean reported at B14 from ratios: compare
say('qPCR B14 constant=0.79; recomputed CFTR5 2^-meanΔCt='+str(2**(-(ct['CFTR5']-ct['HPRT1']).mean()))+' and mean(2^-ΔCt)='+str(cftr5.mean()))
say('F312del_C2 %WT using exact 2^-meanΔCt='+str(100*c2.mean()/((2**(-(ct['CFTR5']-ct['HPRT1']).mean()))*factor)))

say('\n### Figure 7: forskolin concentration-response, refit four-parameter Hill to reported means')
s='Source Data for Figure 7'; ws=wb[s]
x=np.array([ws[f'A{r}'].value for r in range(6,12)],float)
constructs={ 'F312del_C1':('B','C','D'),'F312del_C2':('E','F','G'),'G551D_C4':('H','I','J'),'G551D_C5':('K','L','M'),'WT':('N','O','P'),'F508C':('Q','R','S')}
def hill(logx,bottom,top,logec50,h):
    return bottom+(top-bottom)/(1+10**((logec50-logx)*h))
fits={}
for name,(mc,ms,mn) in constructs.items():
    y=np.array([ws[f'{mc}{r}'].value for r in range(6,12)],float)
    sem=np.array([ws[f'{ms}{r}'].value for r in range(6,12)],float)
    n=np.array([ws[f'{mn}{r}'].value for r in range(6,12)],float)
    sigma=np.where(sem>0,sem,np.nanmedian(sem[sem>0]))
    p0=[min(y),max(y),np.log10(.4),1]
    lb=[-np.inf,0,np.log10(1e-4),.2]; ub=[np.inf,np.inf,np.log10(100),4]
    popt,pcov=curve_fit(lambda xx,*p: hill(np.log10(xx),*p),x,y,p0=p0,sigma=sigma,absolute_sigma=False,bounds=(lb,ub),maxfev=100000)
    pred=hill(np.log10(x),*popt); sse=np.sum((y-pred)**2); r2=1-sse/np.sum((y-y.mean())**2)
    perr=np.sqrt(np.diag(pcov))
    fits[name]=popt
    say(f'{name}: bottom={popt[0]:.4g} top={popt[1]:.4g} EC50={10**popt[2]:.4g} uM (logEC50={popt[2]:.4g}+-{perr[2]:.3g}) hill={popt[3]:.4g} R2={r2:.5g} RMSE={np.sqrt(sse/len(x)):.4g}')
    say(' observed max='+str(y.max())+' at '+str(x[np.argmax(y)])+' uM; mean/SEM/n='+str(list(zip(y,sem,n.astype(int)))))
for name in ['F312del_C1','F312del_C2','G551D_C4','G551D_C5','F508C']:
    say(f'{name}/WT top ratio={fits[name][1]/fits["WT"][1]:.4g}; EC50 ratio={10**(fits[name][2]-fits["WT"][2]):.4g}')

open('/app/analysis/logs/recalc_workbook.log','w').write('\n'.join(out)+'\n')

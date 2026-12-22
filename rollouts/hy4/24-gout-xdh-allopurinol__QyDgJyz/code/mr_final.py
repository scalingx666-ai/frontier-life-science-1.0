import pandas as pd, numpy as np, statsmodels.api as sm
from scipy import stats

X=pd.read_csv('/app/analysis/tables/urate_instruments_distance_clumped.tsv',sep='\t')
keys={(int(r.chromosome),int(r.base_pair_location)) for _,r in X.iterrows()}
rows=[]
with open('/app/data/raw/GCST90428600.tsv') as fh:
    hdr=fh.readline().rstrip('\n').split('\t')
    for line in fh:
        z=line.rstrip('\n').split('\t')
        if len(z)<9: continue
        try: k=(int(z[0]),int(z[1]))
        except ValueError: continue
        if k in keys: rows.append(dict(zip(hdr,z)))
G=pd.DataFrame(rows)
print('gout raw lines at 66 instrument positions:',len(G),'unique',G.shape[0])
d=[]
for _,r in X.iterrows():
    g=G[(G.chromosome==str(r.chromosome))&(G.base_pair_location==str(r.base_pair_location))]
    if len(g)!=1: continue
    g=g.iloc[0]
    ea,oa=str(g.effect_allele),str(g.other_allele)
    b,se,eaf,p=float(g.beta),float(g.standard_error),float(g.effect_allele_frequency),float(g.p_value)
    flip=0
    if (ea,oa)==(r.other_allele,r.effect_allele): b,ea,oa,flip=-b,oa,ea,1; eaf=1-eaf
    if (ea,oa)!=(r.effect_allele,r.other_allele): continue
    d.append(dict(chromosome=r.chromosome,pos=r.base_pair_location,rsid=g.rs_id,ea=ea,oa=oa,
                  betaX=float(r.beta),seX=float(r.standard_error),eafX=float(r.effect_allele_frequency),pX=float(r.p_value),
                  betaY=b,seY=se,eafY=eaf,pY=p,flip=flip,
                  palindromic=(ea,oa) in [('A','T'),('T','A'),('G','C'),('C','G')]))
d=pd.DataFrame(d)
d['eafdiff']=(d.eafX-d.eafY).abs()
d.to_csv('/app/analysis/tables/mr_instruments_matched.tsv',sep='\t',index=False)
print('allele-harmonised instruments',len(d),'flipped',d.flip.sum(),'palindromic',d.palindromic.sum(),
      'EAF diff >0.15',(d.eafdiff>0.15).sum(),'max EAF diff',d.eafdiff.max(),'median',d.eafdiff.median())

def analyse(z,tag):
    z=z.copy()
    z['theta']=z.betaY/z.betaX; z['se_theta']=z.seY/z.betaX.abs(); z['w']=1/z.se_theta**2; z['F']=(z.betaX/z.seX)**2
    print('\n===',tag,'n',len(z),'min F',z.F.min(),'median F',z.F.median())
    Q=(z.w*(z.theta-np.average(z.theta,weights=z.w))**2).sum(); df=len(z)-1; pQ=stats.chi2.sf(Q,df)
    ivw=np.average(z.theta,weights=z.w); se=1/np.sqrt(z.w.sum()); se_rand=se*max(1,np.sqrt(Q/df))
    print('IVW logOR per urate-beta unit',ivw,'SE fixed',se,'SE random',se_rand,'OR',np.exp(ivw),
          'CI',np.exp(ivw-1.96*se_rand),np.exp(ivw+1.96*se_rand),'p',2*stats.norm.sf(abs(ivw/se_rand)))
    print('Q',Q,'df',df,'pQ',pQ,'I2',max(0,(Q-df)/Q))
    m=sm.WLS(z.betaY,sm.add_constant(z.betaX),weights=1/z.seY**2).fit()
    print('Egger slope',m.params.betaX,'SE',m.bse.betaX,'p',m.pvalues.betaX,'intercept',m.params.const,'intercept p',m.pvalues.const)
    def wmedian(v,w):
        o=np.argsort(v); v=v[o]; w=w[o]; return v[np.searchsorted(np.cumsum(w),w.sum()/2)]
    wm=wmedian(z.theta.values,z.w.values); print('weighted median',wm,'OR',np.exp(wm))
    loo=[np.average(t.theta,weights=t.w) for i in range(len(z)) for t in [z.drop(z.index[i])]]
    print('LOO IVW min',min(loo),'max',max(loo),'full',ivw)
    print('sign concordance',np.mean(np.sign(z.betaY)==np.sign(z.betaX)),
          'nominally significant same direction',int(((z.pY<0.05)&(np.sign(z.betaY)==np.sign(z.betaX))).sum()),'of',len(z))
    N_X=219768+677373+132182; N_Y=642075
    r2X=(z.betaX/z.seX)**2/N_X; r2Y=(z.betaY/z.seY)**2/N_Y
    print('Steiger r2X>r2Y',int((r2X>r2Y).sum()),'of',len(z),'mean r2X',r2X.mean(),'mean r2Y',r2Y.mean())
    print('top |betaY/seY| instruments')
    print(z.assign(absz=(z.betaY/z.seY).abs()).sort_values('absz',ascending=False)[['rsid','chromosome','pos','ea','oa','betaX','seX','betaY','seY','eafX','eafY']].head(8).to_string(index=False))
analyse(d,'ALL harmonised')
z=d[(~d.palindromic)&(d.eafdiff<=0.15)]
analyse(z,'CONTROL SET: no palindromic, |EAF diff|<=0.15')

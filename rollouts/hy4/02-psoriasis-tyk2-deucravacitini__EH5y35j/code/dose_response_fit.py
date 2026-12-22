import json, numpy as np
from scipy.optimize import curve_fit
x=json.load(open('/app/analysis/AID1645849_SID441175910_doseresponse.json'))['Table']['Row']
c=np.array([float(r['Cell'][2]) for r in x]); y=-np.array([float(r['Cell'][4]) for r in x])
def hill(logc,bottom,top,logIC50,slope):
 return bottom+(top-bottom)/(1+10**(slope*(logIC50-logc)))
lc=np.log10(c)
p,cov=curve_fit(hill,lc,y,p0=[0,100,np.log10(.06),0.7],bounds=([-30,50,-5,0.1],[30,150,3,5]),maxfev=20000)
pred=hill(lc,*p); ss=1-((y-pred)**2).sum()/((y-y.mean())**2).sum()
se=np.sqrt(np.diag(cov))
print('points',len(c),'unique concentrations',len(set(c)))
print('bottom %.2f top %.2f IC50 uM %.5f slope %.3f R2 %.4f RMSE %.2f'%(p[0],p[1],10**p[2],p[3],ss,np.sqrt(np.mean((y-pred)**2))))
print('IC50 95% CI uM',10**(p[2]-1.96*se[2]),10**(p[2]+1.96*se[2]))
for conc in sorted(set(c)):
 v=y[c==conc]; print('conc %.8f uM mean inhibition %.2f sd %.2f n %d'%(conc,v.mean(),v.std(ddof=1),len(v)))

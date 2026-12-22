import pandas as pd,numpy as np
from scipy import stats,optimize
cols=['BARCODE','SCAN_ID','CELL_LINE_NAME','SANGER_MODEL_ID','TAG','DRUG_ID','CONC','INTENSITY']
d=pd.read_csv('/app/analysis/gdsc1_3drugs_raw.csv',usecols=cols,low_memory=False)
d['plate']=d.BARCODE.astype(str)+'_'+d.SCAN_ID.astype(str)
blank=d[d.TAG=='B'].groupby('plate').INTENSITY.median()
ctrl=d[d.TAG=='NC-0'].groupby('plate').INTENSITY.median()-blank
drug=d[(d.DRUG_ID.isin([34,1,133]))&(d.TAG.str.contains('-S'))].copy()
drug['viability']=(drug.INTENSITY-drug.plate.map(blank))/drug.plate.map(ctrl)
drug=drug[np.isfinite(drug.viability)&np.isfinite(drug.CONC)]
print('drug wells by ID',drug.DRUG_ID.value_counts().to_dict(),'plates',drug.plate.nunique(),'lines',drug.CELL_LINE_NAME.nunique())
# Fusion-positive status from Sanger structural-variant fusion calls
f=pd.read_csv('/app/data/fusions_latest.csv.gz')
fus=set(f[(f.gene_symbol_5prime=='BCR')&(f.gene_symbol_3prime=='ABL1')&(f.in_frame=='Yes')].model_name)
print('BCR->ABL1 in-frame model names',len(fus),sorted(fus))
drug['fusion']=drug.CELL_LINE_NAME.isin(fus)
# mean dose response per line/drug/concentration across replicate plates
m=drug.groupby(['DRUG_ID','CELL_LINE_NAME','fusion','CONC']).viability.median().reset_index()
# normalized empirical AUC (mean viability over log10 concentration range)
def metrics(g):
 g=g.sort_values('CONC'); x=np.log10(g.CONC.values); y=g.viability.values
 auc=np.trapezoid(y,x)/(x[-1]-x[0])
 # linear-interpolated concentration for 50% control viability on log-scale
 ic50=np.nan
 for i in range(len(x)-1):
  if (y[i]-.5)*(y[i+1]-.5)<=0 and y[i]!=y[i+1]:
   ic50=10**(x[i]+(.5-y[i])*(x[i+1]-x[i])/(y[i+1]-y[i])); break
 return pd.Series({'auc':auc,'ic50_interp':ic50,'min_viability':y.min(),'doses':len(y)})
res=m.groupby(['DRUG_ID','CELL_LINE_NAME','fusion']).apply(metrics,include_groups=False).reset_index()
# 4-parameter logistic fit on median responses
def hill(logc,lower,upper,logIC50,slope): return lower+(upper-lower)/(1+10**((logc-logIC50)*slope))
for did,name in [(34,'imatinib'),(1,'erlotinib'),(133,'doxorubicin')]:
 r=res[res.DRUG_ID==did].copy()
 fits=[]
 for _,q in r.iterrows():
  g=m[(m.DRUG_ID==did)&(m.CELL_LINE_NAME==q.CELL_LINE_NAME)].sort_values('CONC')
  x=np.log10(g.CONC.values); y=g.viability.values
  try:
   p,_=optimize.curve_fit(hill,x,y,p0=[0,1,0,1],bounds=([0,.5,-3,.2],[1,2,2,5]),maxfev=20000)
   fits.append(10**p[2])
  except Exception: fits.append(np.nan)
 r['ic50_4pl']=fits
 a=r[r.fusion]; b=r[~r.fusion]
 u=stats.mannwhitneyu(a.auc,b.auc,alternative='less')
 print(f'\n{name} (DRUG_ID {did}): fusion+ n={len(a)}, others n={len(b)}; rawAUC median fusion+={a.auc.median():.3f} others={b.auc.median():.3f}; MWU p(less)={u.pvalue:.3g}')
 print(f'  min viability median fusion+={a.min_viability.median():.3f} others={b.min_viability.median():.3f}; IC50(interp) fusion+ median={a.ic50_interp.median():.4g} uM; fraction fusion+ with IC50<=2uM={a.ic50_interp.notna().mean():.2f}, others={b.ic50_interp.notna().mean():.2f}')
 print(f'  4PL IC50 fusion+ median={a.ic50_4pl.median():.4g} uM; others={b.ic50_4pl.median():.4g} uM')
 if did==34:
  print('  fusion+ per-line raw curves (viability at uM):')
  for _,q in a.sort_values('auc').iterrows():
   g=m[(m.DRUG_ID==did)&(m.CELL_LINE_NAME==q.CELL_LINE_NAME)].set_index('CONC').viability
   vs=' '.join(f'{c:g}:{g.get(c,np.nan):.2f}' for c in [0.0625,0.25,1.0,2.0])
   print(f'    {q.CELL_LINE_NAME:10s} AUC={q.auc:.3f} IC50_interp={q.ic50_interp:.4g} 4PL={q.ic50_4pl:.4g}  {vs}')
  print('  most imatinib-sensitive nonfusion lines:',', '.join(f'{q.CELL_LINE_NAME}({q.auc:.2f})' for _,q in b.sort_values('auc').head(10).iterrows()))
res.to_csv('/app/analysis/gdsc_dose_response_metrics.csv',index=False)

import csv,io,pathlib
import numpy as np,pandas as pd
from scipy.optimize import curve_fit
base=pathlib.Path('/app/data'); out=pathlib.Path('/app/analysis/assay_results')
aids=[2108,2109,2113,2115,2590,2671]
def hill(c,bottom,top,logac50,h): return bottom+(top-bottom)/(1+10**(h*(np.log10(c)-logac50)))
rows=[]
for aid in aids:
    p=base/'pubchem_assays'/f'AID{aid}.csv'
    if not p.exists(): continue
    rd=list(csv.reader(io.StringIO(p.read_text(errors='replace')))); cols=rd[0]
    first=next((i for i,r in enumerate(rd) if r and r[0].isdigit()),len(rd))
    concentration=None
    # RESULT_ATTR_CONC_MICROMOL row gives concentrations aligned to activity columns
    attr=next((i for i,r in enumerate(rd[:first]) if r and r[0]=='RESULT_ATTR_CONC_MICROMOL'),None)
    if attr is not None: concentration=np.array([float(x) if x and x[0].isdigit() else np.nan for x in rd[attr]],dtype=float)
    target=next((dict(zip(cols,r)) for r in rd[first:] if dict(zip(cols,r)).get('PUBCHEM_CID')=='176077'),None)
    if target is None: continue
    acols=[(c,concentration[i]) for i,c in enumerate(cols) if c.startswith('Activity at ') and i<len(concentration) and not np.isnan(concentration[i])]
    c=np.array([v for _,v in acols],float); y=np.array([float(target[name]) if target.get(name) else np.nan for name,_ in acols],float)
    good=np.isfinite(y)&np.isfinite(c)&(c>0)
    c,y=c[good],y[good]
    rec=dict(AID=aid,outcome=target.get('PUBCHEM_ACTIVITY_OUTCOME'),phenotype=target.get('Phenotype'),pubchem_potency_uM=target.get('Potency'),pubchem_efficacy=target.get('Efficacy'),n_points=len(c),max_inhibition_pct=-min(y) if len(y) else np.nan)
    if len(c)>=8 and -min(y)>30:
        try:
            popt,_=curve_fit(hill,c,y,p0=[min(y),0,np.log10(c[np.argmin(np.abs(y-(max(y)+min(y))/2))]),1],
                bounds=([-200,-20,-12,.1],[20,50,3,5]),maxfev=20000)
            pred=hill(c,*popt); r2=1-((y-pred)**2).sum()/((y-y.mean())**2).sum()
            rec.update(fit_AC50_uM=10**popt[2],fit_bottom_pct=popt[0],fit_hill=popt[3],fit_R2=r2)
        except Exception as e: rec['fit_error']=str(e)
    else: rec['fit_AC50_uM']=np.nan; rec['fit_hill']=np.nan; rec['fit_R2']=np.nan
    rows.append(rec)
df=pd.DataFrame(rows); df.to_csv(out/'qhts_raw_curve_fits.tsv',sep='\t',index=False)
print('Independent fits to raw qHTS concentration-response rows:'); print(df.to_string(index=False))
# summary-only entries from ESearch/ESummary raw assay summary
s=pd.read_csv(base/'pubchem_assaysummary.tsv',sep='\t')
q=s[s.AID.isin([1467,2100,2101,2107,2112,2109,2108,2113,2115])][['AID','Activity Outcome','Target Accession','Activity Value [uM]','Activity Name','Assay Name']]
print('\nPubChem assay summary records for qHTS glycosidase screens:'); print(q.to_string(index=False))

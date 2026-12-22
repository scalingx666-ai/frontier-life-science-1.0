import pathlib, json
import numpy as np, pandas as pd
base=pathlib.Path('/app/data'); out=pathlib.Path('/app/analysis/assay_results'); out.mkdir(exist_ok=True)
rows=pd.read_csv(base/'migalastat_assay_result_rows.tsv',sep='\t')
summary=pd.read_csv(base/'pubchem_assaysummary.tsv',sep='\t')
# convert standard concentration to micromolar where available
rows['uM']=pd.to_numeric(rows['PubChem Standard Value'],errors='coerce')
# where PubChem Standard Value omitted, standardized value is in nM for active concentrations; use explicit standardized column
def get(aids,stype=None):
    q=rows[rows.AID.isin(aids)].copy()
    if stype: q=q[q['Standard Type']==stype]
    return q[['AID','Assay Name','Standard Type','Standard Relation','uM','Standard Value','Standard Units','PUBCHEM_ACTIVITY_OUTCOME']]
gla_aids=[240937,488405,1435344,1435345,1440004]
g=get(gla_aids,'IC50'); g.to_csv(out/'gla_ic50_raw.tsv',sep='\t',index=False)
print('GLA IC50 rows (uM):'); print(g[['AID','uM','Assay Name']].to_string(index=False))
gla=g.uM.dropna(); print('n',len(gla),'median',gla.median(),'range',gla.min(),gla.max(),'geomean',np.exp(np.log(gla).mean()))
# named selectivity measurements: human or human-derived glycosidases, from assay result rows
sel_aids=[240897,1330606,466672,1330608,466670,1330607,466668,243650,466667,466669,466673,466671,466666,36831,243638,243639,243640,243651,243641,488407]
s=get(sel_aids).copy(); s['selectivity_vs_GLA_median_0p07']=s.uM/gla.median()
s.to_csv(out/'selectivity_measurements.tsv',sep='\t',index=False)
print('\nSelected raw selectivity rows:'); print(s[['AID','Standard Type','Standard Relation','uM','Standard Value','selectivity_vs_GLA_median_0p07','Assay Name']].to_string(index=False))
# functional rescue / perturbation with explicit controls
rescue_aids=[731623,1737129,1330595,1435348,1435368,731624,731625,731626,731627,731628,731629,731630,731632]
r=get(rescue_aids).copy()
# standard text value for activity rows
r=r.merge(rows[['AID','Standard Text Value']],on='AID',how='left') if 'Standard Text Value' in rows else r
r['numeric']=pd.to_numeric(r['Standard Value'],errors='coerce')
r.to_csv(out/'functional_rescue_measurements.tsv',sep='\t',index=False)
print('\nFunctional rescue rows:'); print(r[['AID','Standard Type','numeric','Standard Units','Assay Name']].to_string(index=False))
fc=r[(r['Standard Type']=='FC')&r.numeric.notna()]
print('FC measurements n',len(fc),'range',fc.numeric.min(),fc.numeric.max(),'median',fc.numeric.median())
inivo=[731624,731625,731626,731627,731628,731629,731630,731632]
print('in vivo mouse FC n',sum(fc.AID.isin(inivo)),'range',fc[fc.AID.isin(inivo)].numeric.min(),fc[fc.AID.isin(inivo)].numeric.max())
# closest-paralog result absence in PubChem assay records found by exact phrase
naga=json.load(open(base/'esummary_naga.json'))['result']
assert len(naga['uids'])==9
checks=[]
for aid in naga['uids']:
 p=base/'naga_assays'/f'AID{aid}.csv'; text=p.read_text(errors='replace')
 checks.append(dict(AID=int(aid),assayname=naga[aid]['assayname'],has_CID_176077=(',176077,' in text)))
n=pd.DataFrame(checks); n.to_csv(out/'naga_assay_availability.tsv',sep='\t',index=False)
print('\nNAGA/alpha-N-acetylgalactosaminidase PubChem assays found:',len(n),'with migalastat CID result:',n.has_CID_176077.sum())
print(n.to_string(index=False))

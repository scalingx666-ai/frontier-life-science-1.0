"""MAPK-output transcript signature in TCGA-SKCM, with gene-set and covariate controls."""
import json
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm

expr = pd.DataFrame(json.load(open('/app/data/cbio_expr_extended.json')))
expr['hugoGeneSymbol'] = expr.gene.apply(lambda g: g['hugoGeneSymbol'])
expr['value'] = pd.to_numeric(expr.value)
piv = expr.pivot_table(index='patientId', columns='hugoGeneSymbol', values='value')
log = np.log2(piv + 1)
z = (log - log.mean()) / log.std()
# genotype labels from GDC MAF (produced by 02_tcga_landscape.py)
gt = pd.read_csv('/app/analysis/tables/tcga_expr_by_patient.csv', index_col=0)['group']
gt = gt.reindex(log.index).fillna('other')
print('cohort', log.shape, 'groups', gt.value_counts().to_dict())

erk = [g for g in ['DUSP6','SPRY2','SPRY4','DUSP4','DUSP5','ETV1','ETV4','ETV5','PHLDA1','ERRFI1'] if g in z]
immune = [g for g in ['PTPRC','CD3E','CD8A','GZMB','CD274'] if g in z]
melan = [g for g in ['MITF','PMEL','TYR','MLANA','SOX10'] if g in z]
house = [g for g in ['GAPDH','ACTB','TUBB','PPIA','RPL13A','B2M','HPRT1','GUSB','PGK1','ENO1','LDHA','SDHA'] if g in z]
prolif = [g for g in ['MKI67','TOP2A','BIRC5','CCNB1','CDK1','PCNA','MYC'] if g in z]
print('gene sets:', 'ERK', erk, 'immune', immune, 'melan', melan, 'house', house)

score = z[erk].mean(axis=1)
print('\nERK-OUTPUT SCORE by genotype:')
for g in gt.value_counts().index:
    v = score[gt==g]
    print(' ', g, 'n', len(v), 'mean', round(v.mean(),3), 'sd', round(v.std(),3), 'median', round(v.median(),3))
u,p = stats.mannwhitneyu(score[gt=='V600E'], score[gt=='other'])
print('V600E vs other: U', u, 'p', f'{p:.3g}', 'rank-biserial', round(2*u/(sum(gt=='V600E')*sum(gt=='other'))-1,3))
u2,p2 = stats.mannwhitneyu(score[gt=='NRAS_hot'], score[gt=='other'])
print('NRAS_hot vs other: U', u2, 'p', f'{p2:.3g}', 'rank-biserial', round(2*u2/(sum(gt=='NRAS_hot')*sum(gt=='other'))-1,3))
u3,p3 = stats.mannwhitneyu(score[gt=='V600E'], score[gt=='NRAS_hot'])
print('V600E vs NRAS_hot: p', f'{p3:.3g}')

# control: distribution of V600E-other differences for random same-size gene sets
background = [g for g in z.columns if g not in erk and z[g].notna().sum() > 400]
rng = np.random.default_rng(0)
diffs = np.array([(z[rng.choice(background, len(erk), replace=False)].mean(axis=1)[gt=='V600E'].mean()
                  - z[rng.choice(background, len(erk), replace=False)].mean(axis=1)[gt=='other'].mean()) for _ in range(1)])
# vectorised, correct (same sampled set for both groups)
ds=[]
for _ in range(10000):
    gs = rng.choice(background, len(erk), replace=False)
    s = z[gs].mean(axis=1)
    ds.append(s[gt=='V600E'].mean() - s[gt=='other'].mean())
ds=np.array(ds); obs = score[gt=='V600E'].mean() - score[gt=='other'].mean()
print('\nGENE-SET CONTROL: ERK-score difference', round(obs,3),
      'random 10-gene sets mean', round(ds.mean(),3), 'sd', round(ds.std(),3),
      'empirical p', round((ds>=obs).mean(),5), 'quantile', round((ds<obs).mean(),4))

# covariate control: immune / melanocytic / proliferation scores and BRAF mRNA
X = pd.DataFrame({'immune': z[immune].mean(axis=1), 'melan': z[melan].mean(axis=1),
                  'prolif': z[prolif].mean(axis=1), 'house': z[house].mean(axis=1),
                  'BRAF_mRNA': z['BRAF'], 'v600e': (gt=='V600E').astype(float),
                  'nras': (gt=='NRAS_hot').astype(float)})
m = sm.OLS(score, sm.add_constant(X)).fit()
print('\nMULTIVARIATE OLS on ERK score: coef, p')
for k in m.params.index: print(' ', k, round(m.params[k],3), f'{m.pvalues[k]:.3g}')
print('R2', round(m.rsquared,3), 'n', int(m.nobs))
print('\nSingle-gene V600E-other differences for ERK genes (log2 units, MW p):')
for g in erk:
    a,b=log.loc[gt=='V600E',g],log.loc[gt=='other',g]
    print(' ',g, round(a.mean()-b.mean(),3), f'{stats.mannwhitneyu(a,b)[1]:.3g}')
json.dump({'erk_genes':erk,'score_by_group':{g:{'n':int((gt==g).sum()),'mean':float(score[gt==g].mean()),'sd':float(score[gt==g].std())} for g in gt.value_counts().index},
 'v600e_vs_other':{'U':float(u),'p':float(p)},'nras_vs_other':{'U':float(u2),'p':float(p2)},
 'gene_set_control':{'obs':float(obs),'null_mean':float(ds.mean()),'null_sd':float(ds.std()),'empirical_p':float((ds>=obs).mean())},
 'ols':{k:{'coef':float(m.params[k]),'p':float(m.pvalues[k])} for k in m.params.index},'r2':float(m.rsquared)},
 open('/app/analysis/tables/tcga_expr_controls.json','w'),indent=1)

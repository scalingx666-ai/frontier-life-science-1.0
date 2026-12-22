"""Severity / progression analyses with available controls."""
import sys,gzip,os,numpy as np,pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
sys.path.insert(0,'/app/analysis'); from parse_metadata import meta
from util_stats import corr_with_vector
D='/app/data'
MARK=['COL1A1','COL1A2','COL3A1','FN1','ACTA2','CTHRC1','TAGLN','MYL9','POSTN','LOX','TGFB1','SERPINE1']
def table(g):
    rows=[];b=False
    with gzip.open(f'{D}/{g}_series_matrix.txt.gz','rt',errors='replace') as f:
        for l in f:
            if l.startswith('!series_matrix_table_begin'): b=True; continue
            if l.startswith('!series_matrix_table_end'): break
            if b: rows.append(l.rstrip('\n').split('\t'))
    df=pd.DataFrame(rows[1:],columns=[x.strip('"') for x in rows[0]]).set_index('ID_REF'); df.index=[str(i).strip('"') for i in df.index]
    return df.apply(pd.to_numeric,errors='coerce')
def smeta(g):
    r=meta(f'{D}/{g}_series_matrix.txt.gz'); out=pd.DataFrame({'gsm':r['!Sample_geo_accession'][0],'title':r['!Sample_title'][0]})
    for row in r.get('!Sample_characteristics_ch1',[]):
        keys=[x.split(':')[0].strip() for x in row]; k=max(set(keys),key=keys.count); out[k]=[x.split(': ',1)[-1] for x in row]
    return out.set_index('gsm')

print('=== GSE24206 explicit histology-stage labels (healthy / early IPF / advanced IPF)')
X=table('GSE24206');m=smeta('GSE24206'); p='213109_at'
d=pd.DataFrame({'y':X.loc[p].values,'stage':[0 if v=='healthy' else (1 if v.startswith('early') else 2) for v in m.loc[X.columns,'phenotype']],'gsm':X.columns})
d['patient']=m.loc[d.gsm,'age'].astype(str)+'_'+m.loc[d.gsm,'gender'].astype(str)
print('  n per stage:',d.stage.value_counts().sort_index().to_dict(),'nominal patient clusters',d.patient.nunique())
fit=smf.ols('y ~ stage',d).fit(); print(f'  OLS beta(stage)={fit.params["stage"]:.3f}, se={fit.bse["stage"]:.3f}, p={fit.pvalues["stage"]:.4g}')
print('  patient IDs are not encoded in GEO metadata; paired-lobe random effect not identifiable')
print(f'  Spearman rho(y, ordinal stage)={stats.spearmanr(d.y,d.stage).statistic:.3f}, p={stats.spearmanr(d.y,d.stage).pvalue:.4g}')

print('\n=== GSE53845 severity proxy: diagnostic biopsy (earlier) vs transplant explant (end-stage)')
X=table('GSE53845');m=smeta('GSE53845');p='A_24_P350576'
d=pd.DataFrame({'y':X.loc[p].values,'gsm':X.columns,'source':m.loc[X.columns,'source'].values,'gender':m.loc[X.columns,'gender'].values,'diagnosis':m.loc[X.columns,'diagnosis'].values})
d=d[d.diagnosis=='IPF']
fit=smf.ols('y ~ C(source) + C(gender)',d).fit()
print(f'  transplant (n={(d.source=="transplant").sum()}) vs biopsy (n={(d.source=="biopsy").sum()}): beta={fit.params["C(source)[T.transplant]"]:.3f}, se={fit.bse["C(source)[T.transplant]"]:.3f}, p={fit.pvalues["C(source)[T.transplant]"]:.4g}')

print('\n=== GSE124685 multi-region IPF lungs: TNIK vs data-derived fibrotic-activation score')
F=pd.read_csv(f'{D}/GSE124685_FPKM_Matrix_84_samples.txt.gz',sep='\t');F=F.drop_duplicates('gene_short_name').set_index('gene_short_name')
X=np.log2(F.loc[:,[c for c in F.columns if c.startswith('GSM')]].apply(pd.to_numeric,errors='coerce')+1)
mm=smeta('GSE124685');ipf=[c for c in X.columns if mm.loc[c,'disease state']=='IPF']
Z=X[ipf];zz=Z.sub(Z.mean(1),axis=0).div(Z.std(1)+1e-9,axis=0)
sc=zz.loc[[i for i in X.index if i in MARK]].mean()
pat=mm.loc[ipf,'title'].str.split('.').str[0]
d=pd.DataFrame({'y':X.loc['TNIK',ipf].values,'score':sc.values,'pat':pat.values})
fit=smf.ols('y ~ score',d).fit(); print(f'  IPF regions n={len(d)}: OLS beta={fit.params["score"]:.3f}, p={fit.pvalues["score"]:.4g}, r={stats.pearsonr(d.y,d.score).statistic:.3f}')
mix=smf.mixedlm('y ~ score',d,groups=d.pat).fit(); print(f'  mixed model (patient={d.pat.nunique()}): beta={mix.params["score"]:.3f}, se={mix.bse["score"]:.3f}, p={mix.pvalues["score"]:.4g}')
d['tertile']=pd.qcut(d.score,3,labels=[1,2,3])
print('  TNIK mean by activation-score tertile:',d.groupby('tertile',observed=True).y.mean().to_dict())
print('  Jonckheere-like Spearman rho(TNIK, tertile)=',round(stats.spearmanr(d.y,d.tertile.astype(int)).statistic,3),'p=',round(stats.spearmanr(d.y,d.tertile.astype(int)).pvalue,5))

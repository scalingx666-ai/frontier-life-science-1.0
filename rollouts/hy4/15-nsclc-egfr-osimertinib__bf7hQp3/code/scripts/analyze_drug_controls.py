from pathlib import Path
import json,numpy as np,pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
D=Path('/app/data'); R=Path('/app/analysis/results'); RNG=np.random.default_rng(1219)
model=pd.read_csv(D/'Model.csv')[['ModelID','SangerModelID','CellLineName','OncotreeSubtype']]
geno=pd.read_csv(R/'luad_genotype_effects.csv')[['ModelID','genotype','act_lesions','egfr_effect_26Q1']]
d=pd.read_csv(D/'GDSC2_rescored_public.csv.gz',low_memory=False)
# each line's general sensitivity = median model-free maximal observed effect across all curves
general=d.groupby('SANGER_MODEL_ID').emax_obs.median().rename('general_emax_median')
d=d.join(general,on='SANGER_MODEL_ID')
o=d[d.DRUG_NAME=='Osimertinib'].copy()
o=o.merge(model,left_on='SANGER_MODEL_ID',right_on='SangerModelID',how='left').merge(geno,on='ModelID',how='inner')
print('osimertinib re-scored curves in strict-LUAD genotype table',len(o),o.genotype.value_counts().to_dict())
print('dose range: min/max concentrations',o[['min_conc_uM','max_conc_uM']].drop_duplicates().to_string(index=False))
print(o[o.genotype=='ACT'][['CellLineName','act_lesions','emax_obs','minviab','viab_at_max','ic50_is_concentration','general_emax_median','max_conc_uM']].sort_values('CellLineName').to_string(index=False))
def test(name,x,y,alternative='greater'):
 x=np.asarray(x,float); y=np.asarray(y,float); x=x[~np.isnan(x)]; y=y[~np.isnan(y)]
 obs=x.mean()-y.mean(); pooled=np.r_[x,y]; nx=len(x); cnt=0
 for _ in range(50000):
  p=RNG.permutation(pooled); z=p[:nx].mean()-p[nx:].mean()
  cnt += (z>=obs) if alternative=='greater' else (z<=obs)
 u=stats.mannwhitneyu(x,y,alternative=alternative)
 return dict(test=name,n_act=len(x),n_wt=len(y),mean_act=x.mean(),mean_wt=y.mean(),median_act=np.median(x),median_wt=np.median(y),
             delta=obs,mannwhitney_p=u.pvalue,permutation_p=(cnt+1)/50001,cliffs_delta=(sum((x[:,None]>y[None,:]).ravel())-sum((x[:,None]<y[None,:]).ravel()))/(len(x)*len(y)))
A=o[o.genotype=='ACT']; W=o[o.genotype=='WT']
out={}
for name,col,alt in [('emax_obs','emax_obs','greater'),('viab_at_max','viab_at_max','less'),('general_emax_median','general_emax_median','greater')]:
 out[name]=test(name,A[col],W[col],alt); print('\n',json.dumps(out[name],indent=2))
fit=smf.ols('emax_obs ~ C(genotype, Treatment(reference="WT")) + general_emax_median',data=o).fit()
print('\nOLS emax_obs ~ ACT + general sensitivity:\n',fit.summary().tables[1])
# all-drug empirical selectivity rank: larger ACT-WT emax_obs means mutant-selective killing
wide=d.merge(model,left_on='SANGER_MODEL_ID',right_on='SangerModelID',how='left').merge(geno[['ModelID','genotype']],on='ModelID',how='inner')
piv=wide.pivot_table(index='SANGER_MODEL_ID',columns='DRUG_NAME',values='emax_obs',aggfunc='mean')
labels=wide.drop_duplicates('SANGER_MODEL_ID').set_index('SANGER_MODEL_ID').genotype
acts=piv.index[labels.reindex(piv.index)=='ACT']; wts=piv.index[labels.reindex(piv.index)=='WT']
delta=piv.loc[acts].mean()-piv.loc[wts].mean(); coverage=pd.DataFrame({'n_act':piv.loc[acts].count(),'n_wt':piv.loc[wts].count()})
ok=(coverage.n_act>=3)&(coverage.n_wt>=5); rank=delta[ok].sort_values(ascending=False); pos=list(rank.index).index('Osimertinib')+1
print('\nall-drug emax selectivity rank: drugs',ok.sum(),'osimertinib delta',delta['Osimertinib'],'rank',pos,'fraction',pos/ok.sum())
print('top 10:'); print(rank.head(10).to_string())
# cross-check identity mapping between DepMap AUC matrix and re-scored raw-well table
auc=pd.read_csv(D/'GDSC2_AUC_Matrix.csv',index_col=0)['DPC-000819'].rename('auc')
chk=o[['ModelID','SANGER_MODEL_ID','emax_obs']].join(auc,on='ModelID')
print('\ncorrelation AUC vs model-free emax_obs: n',chk.auc.notna().sum(),'Pearson r,p',stats.pearsonr(chk.dropna().auc,chk.dropna().emax_obs))
rank.rename('delta_emax_ACT_minus_WT').to_csv(R/'rescored_drug_emax_deltas.csv')
out['emax_rank']=int(pos);out['emax_drugs']=int(ok.sum());out['ols_act_coef']=float(fit.params['C(genotype, Treatment(reference="WT"))[T.ACT]']);out['ols_act_p']=float(fit.pvalues['C(genotype, Treatment(reference="WT"))[T.ACT]'])
(R/'drug_controls_summary.json').write_text(json.dumps(out,indent=2))

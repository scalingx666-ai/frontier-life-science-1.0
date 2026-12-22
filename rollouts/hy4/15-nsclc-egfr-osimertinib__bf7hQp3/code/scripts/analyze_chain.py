from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf

ROOT=Path('/app'); DATA=ROOT/'data'; RES=ROOT/'analysis/results'; RES.mkdir(parents=True,exist_ok=True)
RNG=np.random.default_rng(20261219)

def perm_p(x,y,n_perm=100000,lower=True):
    """One-sided permutation of mean(x)-mean(y), lower=True tests x<y."""
    obs=x.mean()-y.mean(); pooled=np.r_[x,y]; nx=len(x); count=0
    for _ in range(n_perm):
        p=RNG.permutation(pooled)
        d=p[:nx].mean()-p[nx:].mean()
        count += (d<=obs) if lower else (d>=obs)
    return obs,(count+1)/(n_perm+1)

def cliffs_delta(x,y):
    """rank-biserial / Cliff's delta for x vs y; negative means x<y."""
    x=np.asarray(x); y=np.asarray(y)
    gt=sum((x[:,None]>y[None,:]).ravel()); lt=sum((x[:,None]<y[None,:]).ravel())
    return (gt-lt)/(len(x)*len(y))

def summarize(name,x,y,lower=True):
    x=np.asarray(x,float); y=np.asarray(y,float); x=x[~np.isnan(x)]; y=y[~np.isnan(y)]
    u=stats.mannwhitneyu(x,y,alternative='less' if lower else 'greater')
    t=stats.ttest_ind(x,y,equal_var=False)
    delta,pp=perm_p(x,y,50000,lower)
    boots=[]
    for _ in range(10000):
        boots.append(RNG.choice(x,len(x),replace=True).mean()-RNG.choice(y,len(y),replace=True).mean())
    return dict(comparison=name,n_x=len(x),n_y=len(y),mean_x=x.mean(),mean_y=y.mean(),
                median_x=np.median(x),median_y=np.median(y),mean_difference=delta,
                bootstrap95=[np.quantile(boots,.025),np.quantile(boots,.975)],
                cohens_d=(x.mean()-y.mean())/np.sqrt(((len(x)-1)*x.var(ddof=1)+(len(y)-1)*y.var(ddof=1))/(len(x)+len(y)-2)),
                cliffs_delta=cliffs_delta(x,y),mannwhitney_U=u.statistic,mannwhitney_p=u.pvalue,
                welch_t=t.statistic,welch_p=t.pvalue,permutation_p=pp)

# --- identity + annotations ---
model=pd.read_csv(DATA/'Model.csv')
mut=pd.read_csv(DATA/'ccle_EGFR_mutations.csv')
cna=pd.read_csv(DATA/'ccle_EGFR_cna.csv')[['sampleId','value']].rename(columns={'value':'egfr_cna'})
rna=pd.read_csv(DATA/'ccle_EGFR_rna.csv')[['sampleId','value']].rename(columns={'value':'egfr_rna'})
sequenced=set(json.load(open(DATA/'cbio_ccle_broad_2019_sequenced.json'))['sampleIds'])
ccle_to_model=dict(zip(model.CCLEName.dropna(),model.ModelID))
mut['ModelID']=mut.sampleId.map(ccle_to_model)
# exact genomic classification of canonical activating lesions from raw protein changes
is_l858r=(mut.proteinChange.astype(str).str.upper()=='L858R')
is_ex19del=(mut.mutationType.astype(str).str.contains('In_Frame_Del',case=False,na=False) &
            mut.proteinPosStart.between(744,747) & mut.proteinPosEnd.between(748,753))
mut['activating']=is_l858r|is_ex19del
mut['lesion']=np.select([is_l858r,is_ex19del],['L858R','exon19_inframe_del'],default='other_EGFR')
act=mut[mut.activating].groupby('sampleId').agg(act_lesions=('lesion',lambda z:';'.join(sorted(set(z)))),act_changes=('proteinChange',lambda z:';'.join(sorted(set(z)))))
any_mut=mut.groupby('sampleId').size().rename('n_egfr_calls').to_frame()
ann=model[['ModelID','CellLineName','StrippedCellLineName','OncotreeLineage','OncotreePrimaryDisease','OncotreeSubtype','OncotreeCode','CCLEName']].copy()
ann['sequenced']=ann.CCLEName.isin(sequenced)
ann=ann.merge(any_mut,left_on='CCLEName',right_index=True,how='left').merge(act,left_on='CCLEName',right_index=True,how='left')
ann['n_egfr_calls']=ann.n_egfr_calls.fillna(0)
ann['genotype']=np.select([ann.act_lesions.notna(),ann.n_egfr_calls>0],['ACT','other_EGFR'],default='WT')
ann.loc[~ann.sequenced,'genotype']='unsequenced'
ann=ann.merge(cna,left_on='CCLEName',right_on='sampleId',how='left').drop(columns='sampleId')
ann=ann.merge(rna,left_on='CCLEName',right_on='sampleId',how='left').drop(columns='sampleId')
ann['luad']=(ann.OncotreeSubtype=='Lung Adenocarcinoma')
ann['nsclc']=(ann.OncotreePrimaryDisease=='Non-Small Cell Lung Cancer')

# --- CRISPR gene effects ---
cr26=pd.read_csv(DATA/'CRISPRGeneEffect_26Q1.csv',index_col=0)
cr25=pd.read_csv(DATA/'CRISPR_25Q3_subsetted.csv',usecols=['depmap_id','EGFR'],index_col=0)
score=cr26['EGFR (1956)'].rename('egfr_effect_26Q1')
score25=cr25['EGFR'].rename('egfr_effect_25Q3')
common=(cr26.quantile(.90)<-0.4)
common_score=cr26.loc[:,common].mean(axis=1).rename('common_essential_control')
print('CRISPR matrices: 26Q1',cr26.shape,'25Q3 EGFR lines',len(cr25),'data-derived common-essential genes',common.sum())
print('26Q1/25Q3 EGFR-score Pearson r',score.corr(score25,method='pearson'),'shared n',len(set(score.index)&set(score25.index)))
ann=ann.join(score,on='ModelID').join(score25,on='ModelID').join(common_score,on='ModelID')

# --- main LUAD, mutation-positive vs WT comparisons ---
main=ann[(ann.luad)&ann.sequenced&ann.egfr_effect_26Q1.notna()&(ann.genotype!='other_EGFR')].copy()
print('\nStrict-LUAD groups:',main.genotype.value_counts().to_dict())
print('ACT lines and lesions:')
print(main[main.genotype=='ACT'][['ModelID','CellLineName','act_lesions','act_changes','egfr_cna','egfr_rna','egfr_effect_26Q1','egfr_effect_25Q3']].sort_values('CellLineName').to_string(index=False))
x=main[main.genotype=='ACT'].egfr_effect_26Q1; y=main[main.genotype=='WT'].egfr_effect_26Q1
r26=summarize('26Q1 EGFR Chronos, ACT vs WT LUAD',x,y)
print('\n',json.dumps(r26,indent=2))
x25=main[main.genotype=='ACT'].egfr_effect_25Q3.dropna(); y25=main[main.genotype=='WT'].egfr_effect_25Q3.dropna()
r25=summarize('25Q3 EGFR Chronos, ACT vs WT LUAD',x25,y25)
print('\n',json.dumps(r25,indent=2))
# controls: common essentials, EGFR copy number and RNA
rc=summarize('26Q1 common-essential control, ACT vs WT LUAD',main[main.genotype=='ACT'].common_essential_control,main[main.genotype=='WT'].common_essential_control)
print('\n',json.dumps(rc,indent=2))
print('CNA ACT/WT means',main.groupby('genotype').egfr_cna.mean().to_dict(),'RNA ACT/WT medians',main.groupby('genotype').egfr_rna.median().to_dict())
print('CNA/RNA group tests',stats.mannwhitneyu(main[main.genotype=='ACT'].egfr_cna.dropna(),main[main.genotype=='WT'].egfr_cna.dropna()),
      stats.mannwhitneyu(main[main.genotype=='ACT'].egfr_rna.dropna(),main[main.genotype=='WT'].egfr_rna.dropna()))
fit=smf.ols('egfr_effect_26Q1 ~ C(genotype, Treatment(reference="WT")) + egfr_cna + np.log1p(egfr_rna) + common_essential_control',data=main).fit()
print('\nOLS:\n',fit.summary().tables[1])
# sensitivity: all NSCLC and all lineages
for label,cohort in [('NSCLC',ann[ann.nsclc]),('all-lineages',ann)]:
 c=cohort[cohort.sequenced&cohort.egfr_effect_26Q1.notna()&(cohort.genotype!='other_EGFR')]
 r=summarize(label+' EGFR Chronos, ACT vs WT',c[c.genotype=='ACT'].egfr_effect_26Q1,c[c.genotype=='WT'].egfr_effect_26Q1)
 print('\n',json.dumps(r,indent=2))

# --- genome-wide specificity control ---
ids=set(main.ModelID); actids=set(main[main.genotype=='ACT'].ModelID); wtids=set(main[main.genotype=='WT'].ModelID)
sub=cr26.loc[sorted(ids)]
diffs=sub.loc[sorted(actids)].mean()-sub.loc[sorted(wtids)].mean()
rank=(diffs<=diffs['EGFR (1956)']).sum()
print('\nGenome-wide differential dependency: genes',len(diffs),'EGFR delta',diffs['EGFR (1956)'],'rank (most mutant-dependent = 1)',rank,'empirical upper-tail fraction',rank/len(diffs))
genes=['EGFR (1956)','ERBB2 (2064)','ERBB3 (2065)','ERBB4 (2066)','KRAS (3845)','TP53 (7157)','MET (4233)','ALK (238)']
print('selected gene deltas:',{g:round(float(diffs[g]),4) for g in genes if g in diffs.index})
diffs.rename('delta_ACT_minus_WT').to_csv(RES/'genomewide_crispr_deltas.csv')
# permutation null for the EGFR gene effect, conditioned on observed group sizes
pooled=np.r_[x.values,y.values]; nx=len(x); perm=np.array([np.mean(RNG.permutation(pooled)[:nx])-np.mean(RNG.permutation(pooled)[nx:]) for _ in range(100000)])
print('EGFR mean-delta permutation p (one-sided lower)', (np.sum(perm<=x.mean()-y.mean())+1)/(len(perm)+1),'null mean/sd',perm.mean(),perm.std())

# --- GDSC2 cellular drug-response convergence ---
auc=pd.read_csv(DATA/'GDSC2_AUC_Matrix.csv',index_col=0)
comp=pd.read_csv(DATA/'PortalCompounds.csv')
osid=comp.loc[comp.InChIKey=='DUYJMQONPNNFPI-UHFFFAOYSA-N','CompoundID'].iloc[0]
print('\nOsimertinib compound record (identity fields only):')
print(comp[comp.CompoundID==osid][['CompoundID','CompoundName','InChIKey','PubChemCID','SMILES']].to_string(index=False))
print('PubChem-matched CID',osid in auc.columns,'AUC non-null',auc[osid].notna().sum())
ann=ann.join(auc[osid].rename('osimertinib_auc'),on='ModelID')
drug=ann[(ann.luad)&ann.sequenced&(ann.genotype!='other_EGFR')&ann.osimertinib_auc.notna()].copy()
dx=drug[drug.genotype=='ACT'].osimertinib_auc; dy=drug[drug.genotype=='WT'].osimertinib_auc
rd=summarize('GDSC2 osimertinib AUC, ACT vs WT LUAD',dx,dy)
print('\n',json.dumps(rd,indent=2))
print('ACT drug lines:')
print(drug[drug.genotype=='ACT'][['ModelID','CellLineName','act_lesions','osimertinib_auc']].sort_values('osimertinib_auc').to_string(index=False))
# pharmacopeia-wide negative-control rank; require at least 5 lines in each group
wide=ann[(ann.luad)&ann.sequenced&(ann.genotype!='other_EGFR')].join(auc,on='ModelID')
a=wide[wide.genotype=='ACT']; w=wide[wide.genotype=='WT']
drugdiff=(a[auc.columns].mean()-w[auc.columns].mean())
coverage=pd.DataFrame({'n_act':a[auc.columns].count(),'n_wt':w[auc.columns].count()})
ok=(coverage.n_act>=4)&(coverage.n_wt>=5)
drugrank=drugdiff[ok].sort_values()
drugrank.name='delta_AUC_ACT_minus_WT'
drugrank.to_csv(RES/'gdsc2_drug_deltas.csv')
rankpos=list(drugrank.index).index(osid)+1
print('drug-rank: compounds tested',ok.sum(),'osimertinib delta',drugdiff[osid],'rank',rankpos,'empirical fraction',rankpos/ok.sum())
print('top 15 mutant-sensitizing compounds:')
print(pd.concat([drugrank.head(15),comp.set_index('CompoundID').CompoundName],axis=1).head(15).to_string())
# unsupervised check: correlation EGFR Chronos effect with osimertinib AUC across LUAD lines
both=ann[(ann.luad)&ann.egfr_effect_26Q1.notna()&ann.osimertinib_auc.notna()]
print('cross-assay Pearson r(EGFR Chronos, osimertinib AUC) n=',len(both),'r,p=',stats.pearsonr(both.egfr_effect_26Q1,both.osimertinib_auc))

# save the analysis table and numerical results
main.to_csv(RES/'luad_genotype_effects.csv',index=False)
wide.to_csv(RES/'luad_gdsc_join.csv',index=False)
out={'identity':{'CID':71496458,'InChIKey':'DUYJMQONPNNFPI-UHFFFAOYSA-N','depmap_compound':osid},
     'crispr_26Q1':r26,'crispr_25Q3':r25,'common_essential_control':rc,
     'gdsc_osimertinib':rd,'genomewide_rank':int(rank),'genomewide_genes':int(len(diffs)),
     'gdsc_drug_rank':int(rankpos),'gdsc_drugs_tested':int(ok.sum()),
     'group_counts':main.genotype.value_counts().to_dict(),
     'ols_act_coefficient':float(fit.params['C(genotype, Treatment(reference="WT"))[T.ACT]']),
     'ols_act_p':float(fit.pvalues['C(genotype, Treatment(reference="WT"))[T.ACT]'])}
(RES/'numerical_summary.json').write_text(json.dumps(out,indent=2))

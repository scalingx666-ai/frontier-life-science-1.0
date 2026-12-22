import pandas as pd,numpy as np,json
from scipy import stats
D='/app/data';from pathlib import Path; R=Path('/app/analysis/results')
main=pd.read_csv(R/'luad_genotype_effects.csv')
ann=pd.read_csv('/app/data/Model.csv')
mut=pd.read_csv(D+'/ccle_EGFR_mutations.csv')
auc=pd.read_csv(D+'/GDSC2_AUC_Matrix.csv',index_col=0)['DPC-000819'].rename('auc')
x=main[main.genotype=='ACT'].egfr_effect_26Q1; y=main[main.genotype=='WT'].egfr_effect_26Q1
print('26Q1 EGFR Chronos: ACT values',sorted(np.round(x,3)),'WT min,max,median',y.min(),y.max(),y.median())
print('WT <= -0.5',int((y<=-0.5).sum()),'WT <= -1',int((y<=-1).sum()),'ACT > -0.5',int((x>-0.5).sum()),'ACT <= -1',int((x<=-1).sum()))
print('T790M co-calls in activating lines',mut[(mut.sampleId.isin(['NCIH1975_LUNG','NCIH3255_LUNG']))&(mut.proteinChange=='T790M')][['sampleId','proteinChange']].to_string(index=False))
print('strict LUAD other-EGFR-mutant lines excluded',((main.genotype=='other_EGFR').sum()))
wide=pd.read_csv(R/'luad_gdsc_join.csv')
w=wide[(wide.genotype=='WT')&wide.auc.notna()] if 'auc' in wide.columns else None
# join AUC directly if not in wide
if 'DPC-000819' in wide.columns: w=wide[(wide.genotype=='WT')&wide['DPC-000819'].notna()][['DPC-000819']].rename(columns={'DPC-000819':'auc'}); aw=wide[(wide.genotype=='ACT')&wide['DPC-000819'].notna()][['DPC-000819']].rename(columns={'DPC-000819':'auc'})
else:
 md=wide[['ModelID','genotype']].join(auc,on='ModelID'); w=md[md.genotype=='WT']; aw=md[md.genotype=='ACT']
print('WT osimertinib AUC n/min/median/max',len(w),w.auc.min(),w.auc.median(),w.auc.max(),'WT AUC <0.6',int((w.auc<0.6).sum()),'<0.7',int((w.auc<0.7).sum()))
print('ACT AUC range',aw.auc.min(),aw.auc.max(),'WT AUC values overlapping ACT range',int(((w.auc>=aw.auc.min())&(w.auc<=aw.auc.max())).sum()))
# other EGFR mutations in strict LUAD sequenced lines
seq=set(json.load(open(D+'/cbio_ccle_broad_2019_sequenced.json'))['sampleIds'])
model=pd.read_csv(D+'/Model.csv')
luad=model[(model.OncotreeSubtype=='Lung Adenocarcinoma')&(model.CCLEName.isin(seq))]
is_l858r=(mut.proteinChange.astype(str).str.upper()=='L858R')
is_ex19del=(mut.mutationType.astype(str).str.contains('In_Frame_Del',case=False,na=False)&mut.proteinPosStart.between(744,747)&mut.proteinPosEnd.between(748,753))
other=mut[mut.sampleId.isin(set(luad.CCLEName))&~(is_l858r|is_ex19del)]
print('strict-LUAD EGFR calls classed other',len(other),'lines',other.sampleId.nunique(),'examples',other[['sampleId','proteinChange']].drop_duplicates().head(20).to_string(index=False))

import pandas as pd, numpy as np, json
D='/app/data/depmap/'
mod=pd.read_csv(D+'Model.csv')
expr=pd.read_csv(D+'OmicsExpressionProteinCodingGenesTPMLogp1.csv',usecols=['Unnamed: 0','ESR1 (2099)','RB1 (5925)','PRMT5 (10419)','PGR (5241)','ERBB2 (2064)','MKI67 (4288)','CDKN2A (1029)','E2F1 (1869)','CCNE1 (898)','WDR77 (79084)']).rename(columns={'Unnamed: 0':'ModelID','ESR1 (2099)':'ESR1','RB1 (5925)':'RB1_expr','PRMT5 (10419)':'PRMT5_expr','PGR (5241)':'PGR','ERBB2 (2064)':'ERBB2','MKI67 (4288)':'MKI67','CDKN2A (1029)':'CDKN2A','E2F1 (1869)':'E2F1','CCNE1 (898)':'CCNE1','WDR77 (79084)':'WDR77_expr'})
dam=pd.read_csv(D+'OmicsSomaticMutationsMatrixDamaging.csv',usecols=['Unnamed: 0','RB1 (5925)','TP53 (7157)']).rename(columns={'Unnamed: 0':'ModelID','RB1 (5925)':'RB1_dam','TP53 (7157)':'TP53_dam'})
cn=pd.read_csv(D+'OmicsCNGene.csv',usecols=['Unnamed: 0','RB1 (5925)','PRMT5 (10419)']).rename(columns={'Unnamed: 0':'ModelID','RB1 (5925)':'RB1_CN','PRMT5 (10419)':'PRMT5_CN'})
eff=pd.read_csv(D+'CRISPRGeneEffect.csv',usecols=['ModelID','PRMT5 (10419)','RB1 (5925)','WDR77 (79084)','PRMT1 (3276)','PRMT7 (54496)','ESR1 (2099)']).rename(columns={'PRMT5 (10419)':'PRMT5_GE','RB1 (5925)':'RB1_GE','WDR77 (79084)':'WDR77_GE','PRMT1 (3276)':'PRMT1_GE','PRMT7 (54496)':'PRMT7_GE','ESR1 (2099)':'ESR1_GE'})
dep=pd.read_csv(D+'CRISPRGeneDependency.csv',usecols=['ModelID','PRMT5 (10419)']).rename(columns={'PRMT5 (10419)':'PRMT5_DP'})
q=pd.read_csv(D+'AchillesScreenQCReport.csv')
qmap=q.groupby('ModelID').agg(qc_n=('ScreenID','size'),qc_auc=('ScreenROCAUC','mean'),qc_nnmd=('ScreenNNMD','mean'),qc_cas=('CasActivity','mean'),qc_double=('ScreenDoublingTime','mean'))
me=pd.read_csv(D+'CRISPRInferredModelEfficacy.csv').set_index('ModelID')
me['model_efficacy']=me.mean(axis=1,skipna=True)
d=(mod.merge(expr,on='ModelID',how='left').merge(dam,on='ModelID',how='left').merge(cn,on='ModelID',how='left').merge(eff,on='ModelID',how='left').merge(dep,on='ModelID',how='left').merge(qmap,on='ModelID',how='left').merge(me[['model_efficacy']],on='ModelID',how='left'))
d['breast']=d.OncotreeLineage.eq('Breast')
d['breast_cancer']=d.breast & d.OncotreePrimaryDisease.isin(['Invasive Breast Carcinoma','Breast Ductal Carcinoma In Situ','Breast Neoplasm, NOS'])
d['ER_meta']=np.where(d.LegacySubSubtype.str.startswith('ERpos',na=False),'ER+',np.where(d.LegacySubSubtype.str.startswith('ERneg',na=False),'ER-','unknown'))
d['ER_expr_pos']=(d.ESR1>=3.0)
d['RB_dam']=(d.RB1_dam>0)
d['RB_del']=(d.RB1_CN<0.60)
d['RB_lowexpr']=(d.RB1_expr<2.0)
d['RB_def']=d.RB_dam|d.RB_del|d.RB_lowexpr
d['target_meta']=d.breast_cancer & d.ER_meta.eq('ER+') & d.RB_def
d['target_expr']=d.breast_cancer & d.ER_expr_pos & d.RB_def
d.to_csv('/app/analysis/depmap_cohort.csv',index=False)
print('rows',len(d),'effect',d.PRMT5_GE.notna().sum(),'expr',d.ESR1.notna().sum(),'breast',d.breast.sum(),'breast_cancer',d.breast_cancer.sum())
for k in ['ER_meta','ER_expr_pos','RB_dam','RB_del','RB_lowexpr','RB_def','target_meta','target_expr']:
 print(k,d[k].value_counts(dropna=False).to_dict(),'withGE',d.loc[d[k]==True if d[k].dtype==bool else d[k].eq('ER+'),'PRMT5_GE'].notna().sum() if k not in ['ER_meta'] else d.loc[d[k].eq('ER+'),'PRMT5_GE'].notna().sum())
cols=['ModelID','CellLineName','LegacySubSubtype','OncotreePrimaryDisease','ESR1','RB1_expr','RB1_dam','RB1_CN','RB_def','PRMT5_GE','PRMT5_DP','PRMT5_expr','PRMT5_CN','model_efficacy','qc_auc']
print('\nER+ breast with omics:')
print(d[d.breast_cancer & d.ER_meta.eq('ER+')][cols].sort_values(['RB_def','RB1_expr'],ascending=[False,True]).to_string(index=False))

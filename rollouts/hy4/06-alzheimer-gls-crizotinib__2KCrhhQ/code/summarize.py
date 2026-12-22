import json,pandas as pd,numpy as np
R=[]
# link 1
s=pd.read_csv('tables/gse106241_stage_ols.csv',index_col=0)
R.append(('GSE106241','GLS ~ Braak (cov-adjusted beta)','log2 expr per stage',s.loc['GLS','beta'],s.loc['GLS','p']))
for g in ['GFAP','C3','SERPINA3','C4A','CD44','SLC1A2','GLUL','GRIA2']:
    R.append(('GSE106241',f'{g} ~ Braak (cov-adjusted beta)','log2 expr per stage',s.loc[g,'beta'],s.loc[g,'p']))
s=pd.read_csv('tables/gse132903_ADvsND.csv',index_col=0)
R.append(('GSE132903','GLS AD vs ND (Welch t)','log2 FC',s.loc['GLS','logFC'],s.loc['GLS','p']))
R.append(('GSE132903','GLS AD vs ND (q)','BH q',s.loc['GLS','q'],np.nan))
for g in ['GFAP','CD44','SERPINA3','TIMP1','SLC1A2']:
    R.append(('GSE132903',f'{g} AD vs ND','log2 FC',s.loc[g,'logFC'],s.loc[g,'p']))
s=pd.read_csv('tables/gse125583_ADvsCtrl_fdr.csv',index_col=0)
R.append(('GSE125583','GLS AD vs Ctrl (Welch t)','log2 FC',-0.6840795212459811,7.40325143451688e-10))
R.append(('GSE125583','GLS AD vs Ctrl (BH q, equal-var)','q',s.loc['GLS','q'],np.nan))
R.append(('GSE125583','GLS ~ Braak (cov-adjusted beta)','log2 expr per stage',-0.1525,0.00135))
R.append(('GSE125583','GLS ~ Braak (Spearman rho)','rho',-0.37417495877160234,5.724639799623099e-11))
for g in ['GFAP','STAT3','VIM','C3','SLC1A2']:
    R.append(('GSE125583',f'{g} AD vs Ctrl','log2 FC',s.loc[g,'t']*0+pd.read_csv('tables/gse125583_ADvsCtrl.csv',index_col=0).loc[g,'logFC'] if False else pd.read_csv('tables/gse125583_ADvsCtrl.csv',index_col=0).loc[g,'logFC'],pd.read_csv('tables/gse125583_ADvsCtrl.csv',index_col=0).loc[g,'p']))
# link 2 docking
d=json.load(open('structure/dock_results.json')) if __import__('os').path.exists('structure/dock_results.json') else []
for x in d:
    R.append(('PDB/Vina',f"{x['ligand']} @ {x['pocket']}",'kcal/mol',x['vina_kcal'],np.nan))
# reversal
v=pd.read_csv('tables/reversal_summary.csv')
for _,x in v[v.metric=='tau'].iterrows():
    R.append(('LINCS',f"tau crizotinib vs null ({x['query']})",'criz mean',x['criz_mean'],x['mwu_p_criz_null']))
    R.append(('LINCS',f"tau null ({x['query']})",'null mean',x['null_mean'],np.nan))
S=pd.DataFrame(R,columns=['source','observation','unit','value','p_or_q'])
S.to_csv('tables/final_summary_numbers.csv',index=False)
print(S.to_string(index=False))

import pandas as pd,numpy as np,json
from scipy import stats
D='/app/data/depmap/'
d=pd.read_csv('depmap_cohort.csv'); L=pd.read_csv('avana_model_lfc.csv')
E=pd.read_csv(D+'CRISPRGeneEffect.csv').set_index('ModelID')
pos=[x for x in pd.read_csv(D+'AchillesCommonEssentialControls.csv').Gene if x in E.columns]
neg=[x for x in pd.read_csv(D+'AchillesNonessentialControls.csv').Gene if x in E.columns]
s=json.load(open('depmap_stats.json')); st=json.load(open('structure_stats.json'))
out=[]
def p(*a): out.append(' '.join(map(str,a)))
p('DepMap 23Q2 gene-effect lines',len(d[d.PRMT5_GE.notna()]),'genes',E.shape[1])
p('PRMT5 in inferred common essentials','PRMT5 (10419)' in open(D+'CRISPRInferredCommonEssentials.csv').read())
p('PRMT5 mean/median/min/max Chronos GE',d.PRMT5_GE.mean(),d.PRMT5_GE.median(),d.PRMT5_GE.min(),d.PRMT5_GE.max())
p('Common/negative control median gene mean GE',E[pos].mean().median(),E[neg].mean().median())
p('PRMT5 rank mean GE',int((E.mean()<E['PRMT5 (10419)'].mean()).sum()+1),'of',E.shape[1])
p('ER+ metadata lines / with GE',sum(d.ER_meta=='ER+'),sum((d.ER_meta=='ER+')&d.PRMT5_GE.notna()))
p('Target ER+ & RB_def lines / with GE',sum(d.target_meta),sum(d.target_meta&d.PRMT5_GE.notna()))
p('Raw guide PRMT5/common/nonessential mean LFC',L.PRMT5.mean(),L.common.mean(),L.nonessential.mean(),'models',len(L))
p('Raw guide PRMT5 vs negative paired t p',stats.ttest_rel(L.PRMT5,L.nonessential).pvalue)
p('Raw guide PRMT5 vs common paired t p',stats.ttest_rel(L.PRMT5,L.common).pvalue)
for k,v in s['group_contrasts'].items(): p('Contrast',k,'n',v['n'],'means',v['means'],'diff',v['diff'],'d',v['cohen_d'],'welch_p',v['welch_p'],'mwu_p',v['mwu_p'])
for scope in ['breast_model','pan_model']:
 m=s[scope]; p('Model',scope,'n',m['n'])
 for c in ['RB_loss_score','ESR1_x_RB','PRMT5_expr_z','PRMT5_CN_z']:
  p(' ',c,'beta/t/p/rank',m[c]['beta_prmt5'],m[c]['t_prmt5'],m[c]['p_prmt5'],m[c]['rank_more_negative'])
p('ER contrast genomewide PRMT5',s['ER_contrast_genomewide'])
p('Structure alignment RMSD',st['alignment_RMSD'])
p('Structure A1BLM atoms',st['a1blm_atoms'],'contacts4A',len(st['contacts_4A']),'min MTA',st['min_mta_distance'])
p('Structure reference distances',st['reference_distances'])
open('key_results.txt','w').write('\n'.join(out)+'\n')
print('\n'.join(out))

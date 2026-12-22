import pandas as pd, numpy as np, json
from scipy import stats
A=pd.read_csv('/app/data/GPL6480.annot.gz',sep='\t',skiprows=28,comment='!',low_memory=False)
sym=A.set_index('ID')['Gene symbol'].astype(str)
D=pd.read_csv('GSE43696_severe_control_allprobes.csv').set_index('probe')
D['symbol']=sym.reindex(D.index).values
D=D[D.symbol.notna()&(D.symbol!='')&(D.symbol!='---')]
D['sym']=D.symbol.str.split('///').str[0]
# collapse probes per symbol: probe with largest absolute t
G=D.assign(abst=D.t.abs()).sort_values('abst',ascending=False).drop_duplicates('sym').set_index('sym')
print('annotated probes',len(D),'collapsed symbols',len(G))
means={n:pd.read_csv(f'/app/data/lincs_means/{n}.tsv.gz',sep='\t',index_col=0).iloc[:,0] for n in
       ['beclomethasone-dipropionate','beclometasone','dexamethasone','fluticasone']}
out=[]
for n,v in means.items():
    common=G.index.intersection(v.index)
    t=G.loc[common,'t']; cd=v.loc[common]
    pearson=stats.pearsonr(t,cd); spearman=stats.spearmanr(t,cd)
    # enrichment: top 500 up in severe vs control among top 500 drug-down
    up=set(t.sort_values(ascending=False).head(500).index); dn=set(cd.sort_values().head(500).index)
    ov=len(up&dn); hyp=stats.hypergeom.sf(ov-1,len(common),500,500)
    # top-500 disease-up drug-CD percentile (low percentile = drug-down)
    pct=cd.rank(pct=True)
    U,p=stats.mannwhitneyu(pct[list(up)],pct.drop(list(up)),alternative='less')
    row={'compound':n,'n_common':len(common),'pearson_t_cd':pearson.statistic,'pearson_p':pearson.pvalue,
         'spearman_t_cd':spearman.statistic,'spearman_p':spearman.pvalue,
         'severe_up500_in_drug_down500':ov,'hyper_p':hyp,'up500_drug_cd_percentile_mean':float(pct[list(up)].mean()),
         'MWU_p_lower':p,'NOS2_disease_t':float(G.loc['NOS2','t']),'NOS2_drug_cd':float(v.get('NOS2',np.nan))}
    out.append(row); print(row)
pd.DataFrame(out).to_csv('signature_convergence.csv',index=False)
json.dump(out,open('signature_convergence.json','w'),indent=1,default=float)

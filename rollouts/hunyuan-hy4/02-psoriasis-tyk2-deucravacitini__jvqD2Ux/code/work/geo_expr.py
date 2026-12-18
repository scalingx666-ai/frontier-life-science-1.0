import gzip,pandas as pd,numpy as np
from scipy.stats import ttest_rel,ttest_ind
f='raw/GSE13355_series_matrix.txt.gz'
meta=[];
with gzip.open(f,'rt') as fh:
    start=None; idx=0
    for line in fh:
        if line.startswith('!Sample_characteristics_ch1'): groups=[x.strip('"') for x in line.rstrip().split('\t')[1:]]
        if line.startswith('!Sample_title'): titles=[x.strip('"') for x in line.rstrip().split('\t')[1:]]
        if line.startswith('!series_matrix_table_begin'): start=idx+1;break
        idx+=1
df=pd.read_csv(f,sep='\t',skiprows=start,compression='gzip')
df=df[df.ID_REF.notna()]
print('matrix',df.shape,'groups',pd.Series(groups).value_counts().to_dict())
sel=pd.read_csv('raw/GPL570_selected_probes.tsv',sep='\t',header=None,names=['ID_REF','symbol','title','entrez'])
sub=df[df.ID_REF.isin(sel.ID_REF)].set_index('ID_REF').join(sel.set_index('ID_REF'))
names={g:np.where(np.array(groups)==g)[0] for g in set(groups)}
X=sub.iloc[:,:len(groups)].apply(pd.to_numeric,errors='coerce')
X.columns=titles
ind=pd.Series(titles).str.extract(r'Individual_(\d+)_')[0].values
res=[]
for probe,sym in zip(sub.index,sub.symbol):
    x=X.loc[probe].values.astype(float)
    inv=np.where(np.array(groups)=='involved skin from cases')[0]; un=np.where(np.array(groups)=='uninvolved skin from cases')[0]; norm=np.where(np.array(groups)=='normal skin from controls')[0]
    d=dict(zip([ind[i] for i in un],[x[i] for i in un]))
    pairs=[(x[i]-d[ind[i]],ind[i]) for i in inv if ind[i] in d]
    pv=ttest_rel([a for a,b in pairs],[0]*len(pairs)).pvalue if len(pairs)>1 else np.nan
    res.append(dict(probe=probe,symbol=sym,n_pairs=len(pairs),mean_log2_involved=np.mean([x[i] for i in inv]),mean_log2_uninvolved=np.mean([x[i] for i in un]),mean_log2_normal=np.mean([x[i] for i in norm]),paired_log2FC=np.mean([a for a,b in pairs]),paired_t_p=pv,unpaired_p=ttest_ind([x[i] for i in inv],[x[i] for i in norm]).pvalue))
o=pd.DataFrame(res).sort_values('symbol');o.to_csv('tables/GSE13355_selected_expression.tsv',sep='\t',index=False)
print(o[o.probe=='205546_s_at'].to_string(index=False,float_format=lambda z:f'{z:.4g}'))
print('\nAll selected:');print(o[['probe','symbol','paired_log2FC','paired_t_p','mean_log2_involved','mean_log2_normal']].to_string(index=False,float_format=lambda z:f'{z:.4g}'))

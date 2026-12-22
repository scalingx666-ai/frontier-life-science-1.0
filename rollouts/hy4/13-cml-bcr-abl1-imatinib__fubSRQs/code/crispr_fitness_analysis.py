import zipfile,pandas as pd,numpy as np
from scipy import stats
z=zipfile.ZipFile('/app/data/Project_Score2_fitness_scores.zip')
fn=[n for n in z.namelist() if 'fold_change' in n][0]
with z.open(fn) as f: d=pd.read_csv(f,sep='\t',skiprows=[1,2,3,4],low_memory=False)
gene=d['Unnamed: 1']; cols=list(d.columns[3:])
fusion=pd.read_csv('/app/data/CCLE_Fusions_20181130.txt',sep='\t',low_memory=False)
ann=pd.read_csv('/app/data/Cell_lines_annotations_20181226.txt',sep='\t',low_memory=False)
positive=fusion[(fusion.LeftGene=='BCR')&(fusion.RightGene=='ABL1')&(fusion.JunctionReadCount>=50)&(fusion.SpanningFragCount>=20)].merge(ann[['depMapID','Name','type_refined','Hist_Subtype1']],left_on='BroadID',right_on='depMapID',how='left')
names=set(x for x in positive.Name.dropna())
# normalize model names for comparison
norm={c:str(c).upper().replace('-','').replace('_','').replace(' ','') for c in cols}
cml=[c for c in cols if norm[c] in set(str(x).upper().replace('-','').replace('_','').replace(' ','') for x in names)]
print('BCR-ABL1 high-support CCLE lines',len(set(positive.BroadID)),'names',sorted(names))
print('matched fitness columns',len(cml),cml)
print('matched diseases',positive[positive.Name.isin([x for x in names])].drop_duplicates('Name')[['Name','type_refined','Hist_Subtype1']].to_string(index=False))
for g in ['ABL1','BCR','RPL23','RPL13A','MYC','EGFR']:
 row=d[gene==g]
 if len(row)==0: continue
 vals=pd.to_numeric(row[cols].iloc[0],errors='coerce')
 x=vals[cml].astype(float).dropna(); y=vals.drop(cml).astype(float).dropna()
 u=stats.mannwhitneyu(x,y,alternative='less')
 print(f'{g:7s} fusion+ mean={x.mean():.3f} median={x.median():.3f} n={len(x)}; others mean={y.mean():.3f} median={y.median():.3f} n={len(y)}; MWU p(less)={u.pvalue:.3g}; percentile of fusion mean={(y<x.mean()).mean():.4f}')
 print('  ',', '.join(f'{c}={vals[c]:.3f}' for c in cml))
# rank ABL1 dependency among 17645 genes for each CML line (more negative = more depleted)
row=d[gene=='ABL1']; vals=pd.to_numeric(row[cols].iloc[0],errors='coerce').astype(float)
for c in cml:
 v=vals[c]; rank=(vals<v).sum()+1
 print(f'ABL1 rank in {c}: {rank}/{vals.notna().sum()} = {rank/vals.notna().sum():.4f}, value {v:.3f}')
# gene-level specificity: difference of mean fusion+ to mean other lines, for all genes
M=d[cols].apply(pd.to_numeric,errors='coerce')
cmean=M[cml].mean(axis=1); omean=M.drop(columns=cml).mean(axis=1)
diff=cmean-omean
order=diff.sort_values().index
print('top selectively depleted genes in BCR-ABL1+ lines:')
for i in order[:15]: print(f'  {gene.iloc[i]:12s} diff={diff.iloc[i]:.3f} CMLmean={cmean.iloc[i]:.3f} other={omean.iloc[i]:.3f}')

"""Controlled TGF-beta activation of normal human lung fibroblasts (GSE178518 raw counts)."""
import sys,gzip,numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
sys.path.insert(0,'/app/analysis'); from parse_metadata import meta
D='/app/data'; T='/app/analysis/tables'
r=meta(f'{D}/GSE178518_series_matrix.txt.gz')
titles=r['!Sample_title'][0]; gsm=r['!Sample_geo_accession'][0]
m=pd.DataFrame({'gsm':gsm,'title':titles})
for row in r['!Sample_characteristics_ch1']:
    k=[x.split(':')[0] for x in row][0]; m[k]=[x.split(': ',1)[-1] for x in row]
m=m.set_index('title')
cnt=pd.read_csv(f'{D}/GSE178518_raw_data.txt.gz',sep='\t',index_col=0)
X=np.log2(cnt.div(cnt.sum(),axis=1)*1e6+1)
ann=pd.read_csv(f'{D}/GSE134692_gene_annotation.txt.gz',sep='\t',index_col=0)
sym=ann.GeneName.to_dict(); X['symbol']=X.index.map(sym)
print('samples',cnt.shape[1],'genes',cnt.shape[0])
print(m.groupby(['inhibitor','stimulation']).size().to_string())
MARK=['COL1A1','COL1A2','COL3A1','FN1','ACTA2','CTHRC1','TAGLN','MYL9','POSTN','LOX','TGFB1','SERPINE1']
V=X.drop(columns=['symbol'])
def contrast(a,b,label):
    a=[c for c in a if c in V.columns]; b=[c for c in b if c in V.columns]
    lfc=V[a].mean(1)-V[b].mean(1); tt,pp=stats.ttest_ind(V[a].values,V[b].values,axis=1,equal_var=False)
    q=multipletests(np.nan_to_num(pp,nan=1),method='fdr_bh')[1]
    res=pd.DataFrame({'lfc':lfc,'t':tt,'p':pp,'q':q,'symbol':X.symbol},index=X.index)
    r_=res.loc['ENSG00000154310']
    print(f'\n=== {label}: n={len(a)} vs {len(b)}')
    print(f'  TNIK log2FC={r_.lfc:.3f}, p={r_.p:.3g}, q={r_.q:.3g}, genome-wide percentile={(lfc<r_.lfc).mean()*100:.2f}%')
    mk=res[res.symbol.isin(MARK)].drop_duplicates('symbol').sort_values('symbol')
    print(f'  activation markers: mean log2FC={mk.lfc.mean():.3f}, median={mk.lfc.median():.3f}, q<0.05={(mk.q<0.05).sum()}/{len(mk)}, Mann-Whitney vs genome p={stats.mannwhitneyu(mk.lfc,res.lfc,alternative="greater").pvalue:.3g}')
    print('  ',[(x.symbol,round(x.lfc,2)) for _,x in mk.iterrows()])
    return res
sel=lambda inh,stim:list(m[(m.inhibitor==inh)&(m.stimulation==stim)].index)
res=contrast(sel('Vehicle A','TGFb'),sel('Vehicle A','Media'),'TGFb vs medium (Vehicle A)')
contrast(sel('Saracatanib','TGFb'),sel('Vehicle A','TGFb'),'Saracatinib+TGFb vs TGFb')
contrast(sel('Nintedanib','TGFb'),sel('Vehicle A','TGFb'),'Nintedanib+TGFb vs TGFb')
contrast(sel('Pirfenidone','TGFb'),sel('Vehicle A','TGFb'),'Pirfenidone+TGFb vs TGFb')
res.to_csv(f'{T}/GSE178518_TGFb_DE.csv')

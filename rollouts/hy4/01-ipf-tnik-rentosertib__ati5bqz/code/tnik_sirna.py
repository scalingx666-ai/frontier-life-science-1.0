"""Controlled TNIK knockdown (GSE216015 raw gene counts) and fibrotic gene-set response."""
import glob, gzip, os, numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
D='/app/data'; T='/app/analysis/tables'
ann=pd.read_csv(f'{D}/GSE134692_gene_annotation.txt.gz',sep='\t',index_col=0)
sym=ann['GeneName'].to_dict()
files=sorted(glob.glob(f'{D}/GSE216015_counts/*.gz'))
recs={}
for f in files:
    g=os.path.basename(f).split('_')[0]
    recs[g]=pd.read_csv(f,sep='\t',usecols=['Feature','Count','CPM'],index_col=0)
cnt=pd.DataFrame({g:v['Count'] for g,v in recs.items()}); cpm=pd.DataFrame({g:v['CPM'] for g,v in recs.items()})
print('samples',cnt.shape,'genes',cpm.shape[0])
# metadata from series matrix
r={}
with gzip.open(f'{D}/GSE216015_series_matrix.txt.gz','rt',errors='replace') as f:
    for l in f:
        if l.startswith('!Sample_'):
            p=l.strip().split('\t'); r.setdefault(p[0],[]).append([x.strip('"') for x in p[1:]])
meta=pd.DataFrame({'gsm':r['!Sample_geo_accession'][0],'title':r['!Sample_title'][0]})
for row in r['!Sample_characteristics_ch1']:
    k=[x.split(':')[0].strip() for x in row][0]; meta[k]=[x.split(': ',1)[-1] for x in row]
meta=meta.set_index('gsm')
print(meta[['title','treatment','treatment timepoint','cell line']].head(8).to_string())
meta['group']=np.where(meta.treatment.str.contains('non-targeting'),'control','siTNIK')
meta['background']=np.where(meta.title.str.contains('TERT'),'TERT','primary')
meta['time']=meta['treatment timepoint']
print('groups:'); print(meta.groupby(['background','time','group']).size().to_string())
# link supplementary files to GSM via filename/title: use series matrix relation field if present
print('sample relation fields:', [k for k in r if 'relation' in k or 'supplementary' in k][:5])
# fallback: file order matches GSM order
print('first 5 GSM',meta.index[:5].tolist(),'first 5 files',[os.path.basename(f).split('_')[0] for f in files[:5]])
cols=list(cpm.columns)
X=np.log2(cpm+1)
X=X[X.sum(1)>0]
V=X.copy(); X['symbol']=X.index.map(sym)
MARK=['COL1A1','COL1A2','COL3A1','FN1','ACTA2','CTHRC1','TAGLN','MYL9','POSTN','LOX','TGFB1','SERPINE1','VIM','CDH1','SNAI1','SNAI2','TWIST1','CCN2','CDH2','MMP2','MMP9','COL4A1','TIMP1','ITGA5','PDGFRB']
for (bg,tm),sub in meta.groupby(['background','time']):
    a=[c for c in sub.index if sub.loc[c,'group']=='siTNIK']; b=[c for c in sub.index if sub.loc[c,'group']=='control']
    a=[c for c in a if c in cols]; b=[c for c in b if c in cols]
    if len(a)<2 or len(b)<2: continue
    lfc=V[a].mean(1)-V[b].mean(1)
    tt,pp=stats.ttest_ind(V[a].values,V[b].values,axis=1,equal_var=False)
    q=multipletests(np.nan_to_num(pp,nan=1),method='fdr_bh')[1]
    res=pd.DataFrame({'lfc':lfc,'t':tt,'p':pp,'q':q,'symbol':X.symbol},index=X.index)
    rnk=res.loc['ENSG00000154310']
    print(f'\n=== {bg} {tm}: siTNIK n={len(a)}, control n={len(b)}')
    print(f'  TNIK log2FC={rnk.lfc:.3f}, t={rnk.t:.2f}, p={rnk.p:.3g}, q={rnk.q:.3g}; genome-wide percentile of effect={(lfc<rnk.lfc).mean()*100:.2f}%')
    mk=res[res.symbol.isin(MARK)].drop_duplicates('symbol').sort_values('symbol')
    print(f'  fibrotic/EMT marker set: mean log2FC={mk.lfc.mean():.3f}, median={mk.lfc.median():.3f}, n={len(mk)}, Wilcoxon vs genome (Mann-Whitney) p={stats.mannwhitneyu(mk.lfc,res.lfc,alternative="less").pvalue:.3g}')
    print('  markers with q<0.05:', [(x.symbol,round(x.lfc,2)) for _,x in mk.iterrows() if x.q<0.05])
    print('  all markers:', [(x.symbol,round(x.lfc,2),round(x.q,3)) for _,x in mk.iterrows()])
    res.to_csv(f'{T}/GSE216015_{bg}_{tm.replace(" ","")}_DE.csv')

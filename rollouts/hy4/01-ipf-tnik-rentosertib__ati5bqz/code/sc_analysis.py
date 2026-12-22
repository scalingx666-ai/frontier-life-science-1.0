"""Single-cell analysis of TNIK vs fibroblast activation (GSE135893 raw 10x counts)."""
import gzip,os,numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
D='/app/data';T='/app/analysis/tables'
genes=[x.strip() for x in gzip.open(f'{D}/GSE135893_genes.tsv.gz','rt')]
bar=[x.strip() for x in gzip.open(f'{D}/GSE135893_barcodes.tsv.gz','rt')]
idx=pd.read_csv(f'{T}/sc_gene_indices.csv').set_index('row')['gene'].to_dict()
rows=sorted(idx)
sel=pd.read_csv(f'{T}/sc_selected.txt',sep=r'\s+',header=None,names=['row','cell','count'])
tot=pd.read_csv(f'{T}/sc_totals.txt',sep=r'\s+',header=None,names=['cell','total']).set_index('cell')['total']
print('matrix: cells',len(bar),'genes',len(genes),'selected nnz',len(sel),'cells with UMI',len(tot))
from scipy.sparse import coo_matrix
ri={r:i for i,r in enumerate(rows)}
sp=coo_matrix((sel['count'].astype(float),([ri[int(r)] for r in sel['row']],sel['cell'].astype(int)-1)),shape=(len(rows),len(bar)))
mat=pd.DataFrame(sp.toarray().astype(np.float32),index=[idx[r] for r in rows],columns=range(1,len(bar)+1))
cp10k=mat.div(tot.reindex(range(1,len(bar)+1)).values,axis=1)*1e4
meta=pd.read_csv(f'{D}/GSE135893_IPF_metadata.csv.gz',index_col=0)
barmap={b:i+1 for i,b in enumerate(bar)}
meta['col']=meta.index.map(barmap)
meta=meta.dropna(subset=['col']); meta['col']=meta.col.astype(int)
md=meta.set_index('col')
print('metadata cells matched to barcodes:',len(md))
print('  validation: Pearson r(matrix total UMI, metadata nCount_RNA) =',round(stats.pearsonr(tot.reindex(md.index).values,md.nCount_RNA.values).statistic,4),'; median ratio =',round(np.median(tot.reindex(md.index).values/md.nCount_RNA.values),4))
sub=cp10k.loc[:,md.index].T
sub=sub.join(md[['Diagnosis','population','celltype','Sample_Name','orig.ident','nCount_RNA','percent.mt']])
sub.to_pickle('/app/analysis/tables/sc_sub.pkl')
MES=['Myofibroblasts','PLIN2+ Fibroblasts','Fibroblasts','HAS1 High Fibroblasts','Smooth Muscle Cells','Mesothelial Cells']
ACT=['COL1A1','COL1A2','COL3A1','FN1','ACTA2','CTHRC1','TAGLN','POSTN','MYL9','LOX','TGFB1','SERPINE1']
print('\n=== TNIK detection and expression by diagnosis and cell type')
for ct in ['Myofibroblasts','PLIN2+ Fibroblasts','Fibroblasts','HAS1 High Fibroblasts','Smooth Muscle Cells','Macrophages','AT2','Ciliated','T Cells']:
    x=sub[sub.celltype==ct]
    for dg in ['Control','IPF','NSIP','cHP','Sarcoidosis']:
        y=x[x.Diagnosis==dg]
        if len(y)<10: continue
        print(f'  {ct:25s} {dg:12s} n={len(y):6d} TNIK+ {(y.TNIK>0).mean()*100:5.1f}% meanCP10k={y.TNIK.mean():6.3f} median={y.TNIK.median():6.3f}')
print('\n=== IPF vs control, mesenchymal subtypes: cell-level Mann-Whitney and donor-level pseudobulk')
for ct in MES:
    x=sub[(sub.celltype==ct)&sub.Diagnosis.isin(['Control','IPF'])]
    a=x[x.Diagnosis=='IPF'].TNIK; b=x[x.Diagnosis=='Control'].TNIK
    if len(a)<10 or len(b)<10: continue
    u=stats.mannwhitneyu(a,b,alternative='two-sided')
    logdiff=np.log2((a.mean()+0.01)/(b.mean()+0.01))
    pb=x.groupby(['Sample_Name','Diagnosis']).apply(lambda g:pd.Series({'tnik':g.TNIK.sum(),'umi':g.nCount_RNA.sum(),'n':len(g)}),include_groups=False).reset_index()
    pb['cp10k']=pb.tnik/pb.umi*1e4
    pi=pb[pb.Diagnosis=='IPF'].cp10k; pc=pb[pb.Diagnosis=='Control'].cp10k
    t=stats.ttest_ind(pi,pc,equal_var=False) if len(pi)>1 and len(pc)>1 else None
    print(f'  {ct:25s}: cells IPF={len(a)} ctrl={len(b)} log2FC(mean)={logdiff:+.2f} MW p={u.pvalue:.3g}; donors IPF={len(pi)} ctrl={len(pc)} meanCP10k {pi.mean():.3f} vs {pc.mean():.3f}'+(f' t-test p={t.pvalue:.3g}' if t else ''))
print('\n=== TNIK correlation with activation score within single cells (mesenchymal subsets)')
for ct in ['Myofibroblasts','PLIN2+ Fibroblasts','Fibroblasts','Smooth Muscle Cells','Mesothelial Cells']:
    x=sub[sub.celltype==ct]
    if len(x)<50: continue
    z=x[ACT].apply(lambda c:(c-c.mean())/(c.std()+1e-9))
    sc=z.mean(1)
    r,p=stats.spearmanr(x.TNIK,sc)
    # negative-control housekeeping genes
    rr={g:stats.spearmanr(x[g],sc).statistic for g in ['ACTB','GAPDH','B2M','RPL13A']}
    print(f'  {ct:25s} n={len(x):5d}: Spearman rho(TNIK, activation score)={r:+.3f} p={p:.3g}; housekeeping rho: '+', '.join(f'{k}={v:+.3f}' for k,v in rr.items()))
print('\n=== TNIK in myofibroblasts vs other mesenchymal populations (IPF only)')
x=sub[(sub.Diagnosis=='IPF')&(sub.population=='Mesenchymal')]
a=x[x.celltype=='Myofibroblasts'].TNIK; b=x[x.celltype!='Myofibroblasts'].TNIK
print(f'  myofibroblasts n={len(a)} mean={a.mean():.3f} vs other mesenchymal n={len(b)} mean={b.mean():.3f}, MW p={stats.mannwhitneyu(a,b).pvalue:.3g}')
print('\n=== Activation-score / cell-composition positive control')
for dg in ['Control','IPF']:
    x=sub[sub.Diagnosis==dg]
    print(f'  {dg}: n={len(x)}, myofibroblast fraction={(x.celltype=="Myofibroblasts").mean()*100:.3f}%, PLIN2+ fibro fraction={(x.celltype=="PLIN2+ Fibroblasts").mean()*100:.3f}%, HAS1 High={(x.celltype=="HAS1 High Fibroblasts").mean()*100:.3f}%')

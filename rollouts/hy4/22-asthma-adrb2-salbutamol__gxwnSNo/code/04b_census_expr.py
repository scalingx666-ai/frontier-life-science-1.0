import cellxgene_census, numpy as np, pandas as pd, json, time
CV='2025-11-08'
DS='9f222629-9e39-47d0-b83f-e08d610c7479'
genes=['ADRB2','ADRB1','ADRB3','PTGER2','PTGER4','VIPR1','VIPR2','CRHR2','CHRM3','CHRM2','HRH1','EDNRA','ADRA1A','ADRA1B','ADRA1D','PTGDR','TBXA2R','GNAS','ADCY6','ADCY9','PRKACA','PRKAR1A','PDE4D','PDE3A','MYLK','ACTA2','TAGLN','CNN1','RGS2','CREB1','NR4A1','KCNMA1','ATP2A2','ITPR1']
celltypes=['tracheobronchial smooth muscle cell','alveolar macrophage','pulmonary alveolar type 2 cell','CD8-positive, alpha-beta T cell','multiciliated columnar cell of tracheobronchial tree','CD4-positive, alpha-beta T cell','classical monocyte','capillary endothelial cell','natural killer cell','alveolar type 1 fibroblast cell','plasma cell','pulmonary alveolar type 1 cell','respiratory basal cell','vein endothelial cell','mast cell','lung pericyte','bronchus fibroblast of lung','club cell']
inlist=', '.join("'"+x+"'" for x in celltypes)
gstr=', '.join("'"+x+"'" for x in genes)
obs_filter=f"dataset_id == '{DS}' and disease == 'normal' and cell_type in [{inlist}]"
t=time.time()
with cellxgene_census.open_soma(census_version=CV) as census:
    ad=cellxgene_census.get_anndata(census,organism='Homo sapiens',obs_value_filter=obs_filter,
        var_value_filter=f"feature_name in [{gstr}]",obs_column_names=['cell_type','tissue','disease','dataset_id','raw_sum','assay'])
print('shape',ad.shape,'secs',round(time.time()-t,1))
print('genes',list(ad.var['feature_name']))
obs=ad.obs; X=ad.X.tocsr() if hasattr(ad.X,'tocsr') else np.asarray(ad.X)
cpm=X.multiply(1e4/obs['raw_sum'].values[:,None]) if hasattr(X,'multiply') else np.asarray(X)*1e4/obs['raw_sum'].values[:,None]
cpm=cpm.tocsr() if hasattr(cpm,'tocsr') else cpm
res=[]
for ct,g in obs.groupby('cell_type',observed=True):
    ix=g.index.values
    positions=obs.index.get_indexer(ix)
    sub=cpm[positions]
    for j,gene in enumerate(ad.var['feature_name']):
        v=sub[:,j]
        v=np.asarray(v.todense()).ravel() if hasattr(v,'todense') else np.asarray(v).ravel()
        res.append(dict(cell_type=ct,gene=gene,n=len(ix),mean_cpm=float(v.mean()),pct_detected=float((v>0).mean()*100),sum_counts=float((X[positions,j].sum() if hasattr(X[positions,j],'sum') else X[positions,j]).sum() if hasattr(X[positions,j],'sum') else np.asarray(X[positions,j]).sum())))
df=pd.DataFrame(res)
# fix sum_counts using raw counts
for ct,g in obs.groupby('cell_type',observed=True):
    pos=obs.index.get_indexer(g.index.values)
    for j,gene in enumerate(ad.var['feature_name']):
        col=X[pos,j]; s=np.asarray(col.todense()).sum() if hasattr(col,'todense') else np.asarray(col).sum()
        df.loc[(df.cell_type==ct)&(df.gene==gene),'sum_counts']=float(s)
df.to_csv('tables/census_lung_gene_by_celltype.csv',index=False)
print('\n== ADRB2 / ADRB1 / relaxant receptors in normal lung HLCA cells (mean counts per 10k)')
piv=df.pivot(index='cell_type',columns='gene',values='mean_cpm')
print(piv[['ADRB2','ADRB1','ADRB3','PTGER2','PTGER4','VIPR1','VIPR2','CRHR2','ACTA2','MYLK']].round(3).sort_values('ADRB2',ascending=False).to_string())
print('\n== detection % in airway smooth muscle and selected types')
det=df.pivot(index='cell_type',columns='gene',values='pct_detected')
print(det[['ADRB2','ADRB1','CHRM3','HRH1','GNAS','ADCY9','PRKACA','ACTA2']].round(2).sort_values('ADRB2',ascending=False).to_string())
asm='tracheobronchial smooth muscle cell'
print('\n== ASM receptor ranking (mean CPM)')
print(piv.loc[asm,['ADRB2','ADRB1','ADRB3','PTGER2','PTGER4','VIPR1','VIPR2','CRHR2','CHRM3','CHRM2','HRH1','EDNRA','ADRA1A','ADRA1B','ADRA1D','PTGDR','TBXA2R']].sort_values(ascending=False).round(4).to_string())
print('\n== ASM signalling gene mean CPM')
print(piv.loc[asm,['GNAS','ADCY6','ADCY9','PRKACA','PRKAR1A','PDE4D','PDE3A','MYLK','ACTA2','TAGLN','CNN1','RGS2','CREB1','NR4A1','KCNMA1','ATP2A2','ITPR1']].round(3).to_string())
# fold enrichment ASM vs median of other cell types
rel=piv[['ADRB2','ADRB1','ADRB3','PTGER2','PTGER4','VIPR1','VIPR2','CRHR2']]
oth=rel.drop(index=asm)
print('\n== ADRB2 ASM / (median other cell type) fold:',round(rel.loc[asm,'ADRB2']/oth['ADRB2'].median(),2),'rank of ASM across',len(rel),'cell types:',int((rel['ADRB2']>=rel.loc[asm,'ADRB2']).sum()))
print('n ASM cells',int(piv.shape[0]),'cell types',len(piv))

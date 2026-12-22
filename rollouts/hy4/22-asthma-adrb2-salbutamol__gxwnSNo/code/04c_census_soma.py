import cellxgene_census, numpy as np, pandas as pd, pyarrow as pa, time
CV='2025-11-08'; DS='9f222629-9e39-47d0-b83f-e08d610c7479'
genes=['ADRB2','ADRB1','ADRB3','PTGER2','PTGER4','VIPR1','VIPR2','CRHR2','CHRM3','CHRM2','HRH1','EDNRA','ADRA1A','ADRA1B','ADRA1D','PTGDR','TBXA2R','GNAS','ADCY6','ADCY9','PRKACA','PRKAR1A','PDE4D','PDE3A','MYLK','ACTA2','TAGLN','CNN1','RGS2','CREB1','NR4A1','KCNMA1','ATP2A2','ITPR1']
celltypes=['tracheobronchial smooth muscle cell','alveolar macrophage','pulmonary alveolar type 2 cell','CD8-positive, alpha-beta T cell','multiciliated columnar cell of tracheobronchial tree','CD4-positive, alpha-beta T cell','classical monocyte','capillary endothelial cell','natural killer cell','alveolar type 1 fibroblast cell','plasma cell','pulmonary alveolar type 1 cell','respiratory basal cell','vein endothelial cell','mast cell','lung pericyte','bronchus fibroblast of lung','club cell']
inlist=', '.join("'"+x+"'" for x in celltypes); gstr=', '.join("'"+x+"'" for x in genes)
obs_filter=f"dataset_id == '{DS}' and disease == 'normal' and cell_type in [{inlist}]"
t=time.time()
with cellxgene_census.open_soma(census_version=CV) as census:
    hs=census['census_data']['homo_sapiens']
    var=hs.ms['RNA'].var.read(value_filter=f"feature_name in [{gstr}]",column_names=['soma_joinid','feature_name']).concat().to_pandas()
    obs=hs.obs.read(value_filter=obs_filter,column_names=['soma_joinid','cell_type','raw_sum','assay','tissue']).concat().to_pandas()
    print('var',len(var),'obs',len(obs),'time',round(time.time()-t,1),flush=True)
    oids=np.sort(obs['soma_joinid'].values.astype('int64')); vids=np.sort(var['soma_joinid'].values.astype('int64'))
    tb=hs.ms['RNA'].X['raw'].read(coords=(oids,vids)).coos().concat()
    sc=tb.to_scipy(); sc=sc.tocoo()
    coo=pd.DataFrame({'soma_dim_0':sc.row.astype('int64'),'soma_dim_1':sc.col.astype('int64'),'value':sc.data})
print('nonzero entries',len(coo),'time',round(time.time()-t,1),flush=True)
print('coo cols',list(coo.columns))
id2gene=dict(zip(var['soma_joinid'],var['feature_name'])); id2cell=dict(zip(obs['soma_joinid'],obs['cell_type'])); id2sum=dict(zip(obs['soma_joinid'],obs['raw_sum']))
coo['gene']=coo['soma_dim_1'].map(id2gene); coo['cell_type']=coo['soma_dim_0'].map(id2cell)
coo['cpm']=coo['value']*1e4/coo['soma_dim_0'].map(id2sum)
n=obs.groupby('cell_type').size().to_dict()
g=coo.groupby(['cell_type','gene'])['cpm'].agg(['sum','count']).reset_index()
g['n']=g['cell_type'].map(n); g['mean_cpm']=g['sum']/g['n']; g['pct_detected']=100*g['count']/g['n']
gs=coo.groupby(['cell_type','gene'])['value'].sum().reset_index().rename(columns={'value':'sum_counts'})
out=g.merge(gs,on=['cell_type','gene'])[['cell_type','gene','n','mean_cpm','pct_detected','sum_counts']]
# add zero rows
idx=pd.MultiIndex.from_product([sorted(n),genes],names=['cell_type','gene'])
out=out.set_index(['cell_type','gene']).reindex(idx,fill_value=0).reset_index(); out['n']=out['cell_type'].map(n)
out.to_csv('tables/census_lung_gene_by_celltype.csv',index=False)
piv=out.pivot(index='cell_type',columns='gene',values='mean_cpm')
det=out.pivot(index='cell_type',columns='gene',values='pct_detected')
print('\n== ADRB2 and relaxant receptors, mean counts per 10k (normal HLCA cells)')
print(piv[['ADRB2','ADRB1','ADRB3','PTGER2','PTGER4','VIPR1','VIPR2','CRHR2','ACTA2','MYLK']].round(3).sort_values('ADRB2',ascending=False).to_string())
print('\n== detection %')
print(det[['ADRB2','ADRB1','CHRM3','HRH1','GNAS','ADCY9','PRKACA','ACTA2']].round(2).sort_values('ADRB2',ascending=False).to_string())
asm='tracheobronchial smooth muscle cell'
print('\n== ASM receptor ranking (mean CPM)')
print(piv.loc[asm,['ADRB2','ADRB1','ADRB3','PTGER2','PTGER4','VIPR1','VIPR2','CRHR2','CHRM3','CHRM2','HRH1','EDNRA','ADRA1A','ADRA1B','ADRA1D','PTGDR','TBXA2R']].sort_values(ascending=False).round(4).to_string())
print('\n== ASM signalling genes (mean CPM)')
print(piv.loc[asm,['GNAS','ADCY6','ADCY9','PRKACA','PRKAR1A','PDE4D','PDE3A','MYLK','ACTA2','TAGLN','CNN1','RGS2','CREB1','NR4A1','KCNMA1','ATP2A2','ITPR1']].round(3).to_string())
oth=piv.drop(index=asm)['ADRB2']
print('\n== ADRB2 ASM vs median other cell type fold',round(piv.loc[asm,'ADRB2']/oth.median(),2),'rank',int((piv['ADRB2']>=piv.loc[asm,'ADRB2']).sum()),'of',len(piv))

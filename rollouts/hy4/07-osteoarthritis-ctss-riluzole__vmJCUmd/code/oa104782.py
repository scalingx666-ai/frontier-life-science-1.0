import os, gzip, json
import numpy as np, pandas as pd
from scipy import stats
import scanpy as sc
from statsmodels.stats.multitest import multipletests
OUT='/app/analysis/oa104782'; os.makedirs(OUT,exist_ok=True)
sc.settings.verbosity=0
counts=pd.read_csv('/app/data/GSE104782_allcells_UMI_count.txt.gz',sep='\t',index_col=0)
meta=pd.read_excel('/app/data/GSE104782_Table_Cell_quality_information_and_clustering_information.xlsx').set_index('Cell')
print('count matrix genes x cells',counts.shape,'sum',counts.values.sum(),'max',counts.values.max())
X=counts.T.loc[meta.index].astype(np.float32)
adata=sc.AnnData(X=X,obs=meta.copy())
adata.var_names_make_unique()
adata.obs['patient']=adata.obs.index.str.extract(r'^(OA\d+)_')[0].to_numpy()
adata.obs['stratum']=adata.obs.index.str.extract(r'_S(\d+)\.')[0].astype(int).to_numpy()
adata.obs['total_umi']=np.asarray(adata.X.sum(axis=1)).ravel()
adata.obs['detected']=np.asarray((adata.X>0).sum(axis=1)).ravel()
mito=adata.var_names.str.startswith('MT-')
adata.obs['pct_mito']=np.asarray(adata.X[:,mito].sum(axis=1)).ravel()/np.maximum(adata.obs.total_umi,1)*100
print('QC all',adata.obs[['total_umi','detected','pct_mito','Gene number']].describe().round(2).to_string())
print('annotated',adata.obs.Cluster.notna().sum(),'unannotated',adata.obs.Cluster.isna().sum())
# Primary: all high-quality annotated chondrocytes as defined by depositor QC
adata=adata[adata.obs.Cluster.notna()].copy()
sc.pp.normalize_total(adata,target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata,n_top_genes=2000,flavor='seurat')
adata.raw=adata
hv=adata[:,adata.var.highly_variable].copy()
sc.pp.scale(hv,max_value=10)
sc.tl.pca(hv,n_comps=30,svd_solver='arpack')
sc.pp.neighbors(hv,n_neighbors=15,n_pcs=20)
sc.tl.leiden(hv,resolution=0.8,key_added='leiden',flavor='igraph',n_iterations=2,directed=False)
adata.obs['leiden']=hv.obs.leiden.values
gene='CTSS'
expr=np.asarray(adata[:,gene].X.todense() if hasattr(adata[:,gene].X,'todense') else adata[:,gene].X).ravel()
det=(expr>0)
logcpm=np.log2(np.asarray(adata.X.todense() if hasattr(adata.X,'todense') else adata.X)+1) # log1p(CP10K)
genes=list(adata.var_names); gi={g:i for i,g in enumerate(genes)}
cat_genes=[g for g in ['MMP1','MMP3','MMP9','MMP13','ADAMTS4','ADAMTS5','COL10A1','RUNX2','IL1B','TNF','CXCL8','CCL2','CTSB','CTSL'] if g in gi]
ana_genes=[g for g in ['SOX9','COL2A1','ACAN','PRG4','COMP','COL9A1','COL11A1','COL11A2'] if g in gi]
cmat=np.asarray(adata.X.todense() if hasattr(adata.X,'todense') else adata.X)
# module scores: mean z-score of log-normalized genes (z across annotated cells), balanced control not necessary for within-cell correlation
def module_score(glist):
    z=(cmat[:,[gi[g] for g in glist]]-cmat[:,[gi[g] for g in glist]].mean(0))/np.maximum(cmat[:,[gi[g] for g in glist]].std(0),.01)
    return z.mean(1)
adata.obs['catabolic_score']=module_score(cat_genes)
adata.obs['anabolic_score']=module_score(ana_genes)
print('module genes catabolic',cat_genes,'anabolic',ana_genes)
# cluster summaries and Wilcoxon tests
rows=[]
for cl in sorted(adata.obs.Cluster.unique()):
    a=adata.obs.Cluster==cl; x=expr[a]; y=expr[~a]
    u,p=stats.mannwhitneyu(x,y,alternative='two-sided')
    n1,n2=len(x),len(y); rb=2*u/(n1*n2)-1
    rows.append(dict(cluster=cl,n=n1,detected=round((x>0).mean(),4),mean_log=round(x.mean(),4),median_log=round(np.median(x),4),
      mean_CP10K=round(np.expm1(x).mean(),3),other_mean_log=round(y.mean(),4),log2_ratio_meanCP10K=round(np.log2(np.expm1(x).mean()/np.expm1(y).mean()),4),
      wilcoxon_U=u,p=p,rank_biserial=rb,catabolic_score=adata.obs.loc[a,'catabolic_score'].mean(),anabolic_score=adata.obs.loc[a,'anabolic_score'].mean(),
      cells_by_patient=adata.obs.loc[a].groupby('patient').size().to_dict()))
res=pd.DataFrame(rows); res['q_BH']=multipletests(res.p,method='fdr_bh')[1]; res.to_csv(f'{OUT}/cluster_CTSS.csv',index=False)
print('\nCLUSTER CTSS SUMMARY\n',res.drop(columns=['cells_by_patient']).round(5).to_string(index=False))
# patient-stratified permutation for each cluster: preserve cluster sizes within patient
rng=np.random.default_rng(20261220); nperm=10000
patients=adata.obs.patient.values; clabs=adata.obs.Cluster.values
pidx=[np.flatnonzero(patients==pat) for pat in np.unique(patients)]
rkeys=rng.random((nperm,len(patients)))
fake=np.empty((nperm,len(patients)),dtype='U10')
for idx in pidx:
    ranks=np.argsort(np.argsort(rkeys[:,idx],axis=1),axis=1)
    fake[:,idx]=clabs[idx][ranks]
perm_rows=[]
for cl in sorted(set(clabs)):
    obs=expr[clabs==cl].mean()-expr[clabs!=cl].mean()
    iscl=(fake==cl)
    ncl=iscl.sum(1); ntot=len(expr)-ncl
    diff=(iscl*expr).sum(1)/ncl-((~iscl)*expr).sum(1)/ntot
    ge=(np.abs(diff)>=abs(obs)-1e-12).sum()
    perm_rows.append(dict(cluster=cl,observed=obs,perm_p=(ge+1)/(nperm+1)))
pd.DataFrame(perm_rows).to_csv(f'{OUT}/patient_stratified_perm.csv',index=False)
print('\nPATIENT-STRATIFIED PERMUTATION\n',pd.DataFrame(perm_rows).round(5).to_string(index=False))
# marker genes by supplied cluster
sc.tl.rank_genes_groups(adata,'Cluster',method='wilcoxon',pts=True)
mark=pd.DataFrame()
for cl in sorted(adata.obs.Cluster.unique()):
    d=sc.get.rank_genes_groups_df(adata,group=cl).head(20); d['cluster']=cl; mark=pd.concat([mark,d])
mark.to_csv(f'{OUT}/cluster_markers.csv',index=False)
print('\nTOP MARKERS PER CLUSTER')
for cl in sorted(adata.obs.Cluster.unique()):
    d=sc.get.rank_genes_groups_df(adata,group=cl).head(12)
    print(cl,', '.join(f"{r.names}({r.logfoldchanges:.2f})" for _,r in d.iterrows()))
# CTSS rank among genes for each cluster
for cl in sorted(adata.obs.Cluster.unique()):
    d=sc.get.rank_genes_groups_df(adata,group=cl)
    r=d[d.names=='CTSS']
    if len(r): print('CTSS marker rank',cl,'rank',r.index[0]+1,'logFC',r.logfoldchanges.iloc[0],'p',r.pvals.iloc[0],'q',r.pvals_adj.iloc[0])
# correlations on cells and on patient x stratum pseudobulk
cor=[]
for level,dat in [('cell',adata.obs.assign(CTSS=expr))]:
    for name,col in [('catabolic','catabolic_score'),('anabolic','anabolic_score')]+[(g,g) for g in []]:
        r,p=stats.spearmanr(dat.CTSS,dat[col]); cor.append(dict(level=level,variable=name,n=len(dat),rho=r,p=p))
# individual genes
for g in cat_genes+ana_genes+['MMP2','MMP14','COL1A1','COL3A1','ACAN','COL2A1','SOX9']:
    if g in gi and g!='CTSS':
        r,p=stats.spearmanr(expr,cmat[:,gi[g]]); cor.append(dict(level='cell',variable=g,n=len(expr),rho=r,p=p))
# pseudobulk: sum counts on raw counts (adata.raw.X has normalized log); use count matrix subset
raw=counts.T.loc[adata.obs.index]
pb=raw.groupby([adata.obs.patient,adata.obs.stratum]).sum()
cpm=pb.div(pb.sum(axis=1),axis=0)*1e6
logc=np.log2(cpm+1)
pbmeta=pd.DataFrame(index=pb.index)
for glist,name in [(cat_genes,'catabolic'),(ana_genes,'anabolic')]:
    z=(logc[glist]-logc[glist].mean())/logc[glist].std(); pbmeta[name]=z.mean(axis=1)
pbmeta['CTSS']=logc['CTSS']; pbmeta['stratum']=[x[1] for x in pb.index]; pbmeta['patient']=[x[0] for x in pb.index]
pbmeta.to_csv(f'{OUT}/pseudobulk_patient_stratum.csv')
for name in ['catabolic','anabolic','stratum']:
    r,p=stats.spearmanr(pbmeta.CTSS,pbmeta[name]); cor.append(dict(level='patient_x_stratum',variable=name,n=len(pbmeta),rho=r,p=p))
for g in cat_genes+ana_genes:
    if g!='CTSS':
        r,p=stats.spearmanr(logc.CTSS,logc[g]); cor.append(dict(level='patient_x_stratum',variable=g,n=len(logc),rho=r,p=p))
cdf=pd.DataFrame(cor); cdf['q_BH']=np.nan
for lev,d in cdf.groupby('level'): cdf.loc[d.index,'q_BH']=multipletests(d.p,method='fdr_bh')[1]
cdf.to_csv(f'{OUT}/CTSS_correlations.csv',index=False)
print('\nCORRELATIONS\n',cdf.sort_values(['level','q_BH']).round(6).to_string(index=False))
# pseudobulk trend by stratum with patient fixed effects (OLS)
import statsmodels.formula.api as smf
m=smf.ols('CTSS ~ stratum + C(patient)',data=pbmeta).fit()
print('\nPSEUDOBULK TREND stratum coefficient',m.params['stratum'],'p',m.pvalues['stratum'],'R2',m.rsquared)
pbr=pbmeta.reset_index(drop=True)
print('stratum mean CTSS CPM log2',pbr.groupby('stratum').CTSS.mean().round(3).to_dict())
print('stratum mean catabolic',pbr.groupby('stratum').catabolic.mean().round(3).to_dict())
print('stratum mean anabolic',pbr.groupby('stratum').anabolic.mean().round(3).to_dict())
# Leiden de novo clusters summary
lr=[]
for cl in sorted(adata.obs.leiden.unique(),key=int):
    a=adata.obs.leiden==cl; x=expr[a]; y=expr[~a]
    u,p=stats.mannwhitneyu(x,y,alternative='two-sided')
    lr.append(dict(leiden=cl,n=a.sum(),detected=(x>0).mean(),mean_log=x.mean(),p=p,catabolic=adata.obs.loc[a,'catabolic_score'].mean(),anabolic=adata.obs.loc[a,'anabolic_score'].mean(),top_supplied=adata.obs.loc[a,'Cluster'].value_counts().head(3).to_dict()))
ldf=pd.DataFrame(lr); ldf['q_BH']=multipletests(ldf.p,method='fdr_bh')[1]
ldf.to_csv(f'{OUT}/leiden_CTSS.csv',index=False)
print('\nLEIDEN CTSS\n',ldf.round(5).to_string(index=False))
# marker gene means and detection by supplied cluster
marker_matrix=[]
for g in ['CTSS']+cat_genes+ana_genes:
    if g in gi:
        row={'gene':g}
        for cl in sorted(adata.obs.Cluster.unique()):
            a=adata.obs.Cluster==cl; row[cl+'_meanCP10K']=np.expm1(expr[adata.obs.index.get_loc(adata.obs.index[a])] if False else cmat[a.values,gi[g]]).mean()
        marker_matrix.append(row)
mm=pd.DataFrame(marker_matrix).set_index('gene').round(2); mm.to_csv(f'{OUT}/marker_means_CP10K.csv')
print('\nGENE MEANS CP10K BY CLUSTER\n',mm.to_string())
# write compact normalized matrix for cross-check
np.save(f'{OUT}/lognorm.npy',cmat.astype(np.float32)); pd.Series(genes).to_csv(f'{OUT}/genes.txt',index=False,header=False); adata.obs.to_csv(f'{OUT}/cellmeta.csv')

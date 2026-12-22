import sys,os
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
which=sys.argv[1]; dirpath=f'/app/analysis/oa{which}'
G=pd.read_csv(dirpath+'/selected_genes.txt',header=None)[0].tolist(); cols=pd.read_csv(dirpath+'/matrix_columns.txt',header=None)[0].tolist()
M=np.load(dirpath+'/selected_counts.npy'); meta=pd.read_csv(dirpath+'/metadata.csv',index_col=0).loc[cols].copy()
if which=='255460':
    meta=meta.rename(columns={'celltype':'Cell_Type','trait':'Disease','sample':'Sample'})
    tot=meta.nCount_RNA.to_numpy(float)
    meta['Cell_Type']=meta.Cell_Type.astype(str)
    meta['Disease']=meta.Disease.astype(str)
    meta['Sample']=meta.Sample.astype(str)
else:
    tot=np.load(dirpath+'/total_counts.npy')
    meta['Cell_Type']=meta.Cell_Type.astype(str).str.extract(r'^([A-Za-z0-9]+)')[0]
    meta['Sample']=pd.Series(meta.index,index=meta.index).str.extract(r'^([A-Z]+\d+)_')[0]
    meta['Disease']=np.where(meta.Sample.str.startswith('HC'),'Control','OA')
G=np.array(G); gi={g:i for i,g in enumerate(G)}
print('=== dataset',which,'genes',len(G),'cells',M.shape[1],'total counts median',np.median(tot),'min',tot.min(),'max',tot.max())
print('disease counts',meta.Disease.value_counts().to_dict(),'samples',meta.Sample.value_counts().to_dict())
print('cell types',meta.Cell_Type.value_counts().to_dict())
log=np.log1p(M/np.maximum(tot,1)*1e4)
ctss=log[gi['CTSS']]
cat=[g for g in ['MMP1','MMP3','MMP9','MMP13','ADAMTS4','ADAMTS5','COL10A1','RUNX2','IL1B','TNF','CXCL8','CCL2','CTSB','CTSL','CHI3L1','CHI3L2','SOD2','HMOX1','MMP14','MMP2','CD14','LYZ','CD68','PTPRC','ZEB1','CDKN1A','CDKN2A'] if g in gi]
ana=[g for g in ['SOX9','COL2A1','ACAN','PRG4','COMP','COL9A1','COL11A1','COL11A2'] if g in gi]
def mod(gs):
    x=log[[gi[g] for g in gs]].T; return ((x-x.mean(0))/np.maximum(x.std(0),.01)).mean(1)
catscore=mod(cat); anascore=mod(ana)
print('catabolic genes',cat,'anabolic',ana)
# cell-type summaries
rows=[]
for ct in sorted(meta.Cell_Type.unique()):
    a=(meta.Cell_Type==ct).to_numpy(); x=ctss[a]; y=ctss[~a]
    u,p=stats.mannwhitneyu(x,y,alternative='two-sided')
    oa=a&(meta.Disease=='OA').to_numpy(); co=a&(meta.Disease=='Control').to_numpy()
    rows.append(dict(celltype=ct,n=a.sum(),n_OA=oa.sum(),n_Control=co.sum(),detected=(x>0).mean(),mean_logCP10K=x.mean(),mean_CP10K=np.expm1(x).mean(),
      log2FC_vs_other=np.log2(np.expm1(x).mean()/np.expm1(y).mean()),p=p,catabolic=catscore[a].mean(),anabolic=anascore[a].mean(),
      mean_logCP10K_OA=ctss[oa].mean() if oa.sum() else np.nan,mean_logCP10K_Control=ctss[co].mean() if co.sum() else np.nan))
cdf=pd.DataFrame(rows); cdf['q_BH']=multipletests(cdf.p,method='fdr_bh')[1]
cdf['log2FC_OA_vs_Control']=np.log2((np.expm1(cdf.mean_logCP10K_OA)+.001)/(np.expm1(cdf.mean_logCP10K_Control)+.001))
cdf.to_csv(dirpath+'/celltype_CTSS.csv',index=False)
print('\nCELL TYPE CTSS\n',cdf.round(4).to_string(index=False))
# cell-level correlations
cor=[]
for name,v in [('catabolic_score',catscore),('anabolic_score',anascore)]+[(g,log[gi[g]]) for g in cat+ana if g!='CTSS']:
    r,p=stats.spearmanr(ctss,v); cor.append(dict(variable=name,rho=r,p=p,n=len(v)))
c=pd.DataFrame(cor); c['q_BH']=multipletests(c.p,method='fdr_bh')[1]; c.to_csv(dirpath+'/cell_correlations.csv',index=False)
print('\nCELL CORRELATIONS TOP\n',c.reindex(c.q_BH.sort_values().index).head(20).round(6).to_string(index=False))
# disease comparison on cells (descriptive; pseudoreplication caveat)
a=(meta.Disease=='OA').to_numpy(); r,p=stats.mannwhitneyu(ctss[a],ctss[~a],alternative='two-sided')
print('\nCELL-LEVEL OA vs Control CTSS mean logCP10K',ctss[a].mean(),ctss[~a].mean(),'p',p,'detection',(ctss[a]>0).mean(),(ctss[~a]>0).mean())
# pseudobulk sample x celltype
keys=pd.DataFrame({'Sample':meta.Sample.to_numpy(),'Cell_Type':meta.Cell_Type.to_numpy(),'Disease':meta.Disease.to_numpy()})
pb=[]
for (s,ct),idx in keys.groupby(['Sample','Cell_Type']).indices.items():
    total=tot[idx].sum(); row=dict(Sample=s,Cell_Type=ct,Disease=keys.Disease.iloc[idx[0]],n_cells=len(idx),total_counts=total)
    for g in G: row[g]=M[gi[g],idx].sum()/max(total,1)*1e6
    pb.append(row)
P=pd.DataFrame(pb)
for name,gs in [('catabolic',cat),('anabolic',ana)]:
    x=np.log2(P[gs]+1); P[name]=((x-x.mean())/x.std()).mean(axis=1)
P['CTSS_logCPM']=np.log2(P.CTSS+1)
P.to_csv(dirpath+'/pseudobulk.csv',index=False)
print('\nPSEUDOBULK shape',P.shape,'samples',P.Sample.nunique(),'celltypes',P.Cell_Type.nunique())
print('CTSS CPM by sample',P.groupby(['Disease','Sample']).CTSS.mean().round(2).to_string())
print('\nCTSS CPM OA vs control by celltype\n',P.pivot_table(index='Cell_Type',columns='Disease',values='CTSS',aggfunc='mean').round(2).assign(log2FC_oa_control=lambda x: np.log2((x.OA+1)/(x.Control+1))).round(3).to_string())
pbcor=[]
for name in ['catabolic','anabolic']+cat+ana:
    if name in P and name!='CTSS':
        r,p=stats.spearmanr(P.CTSS_logCPM,P[name]); pbcor.append(dict(variable=name,rho=r,p=p,n=len(P)))
pc=pd.DataFrame(pbcor); pc['q_BH']=multipletests(pc.p,method='fdr_bh')[1]; pc.to_csv(dirpath+'/pseudobulk_correlations.csv',index=False)
print('\nPSEUDOBULK CORRELATIONS TOP\n',pc.reindex(pc.q_BH.sort_values().index).head(20).round(6).to_string(index=False))
# donor-level blocked permutation for 324993 (3 HC, 3 OA)
if which=='324993':
    samples=np.array(sorted(P.Sample.unique())); truth=np.array([s.startswith('OA') for s in samples])
    W=P.pivot_table(index='Sample',columns='Cell_Type',values='CTSS_logCPM').loc[samples]
    stat=lambda lab: W[lab].mean().mean()-W[~lab].mean().mean()
    obs=stat(truth); from itertools import combinations
    vals=[]; labs=[]
    for c in combinations(range(6),3):
        lab=np.zeros(6,bool); lab[list(c)]=True; labs.append(lab); vals.append(stat(lab))
    pperm=(np.abs(vals)>=abs(obs)-1e-12).mean()
    print('\nDONOR-LEVEL BLOCKED PERMUTATION statistic mean log2CPM OA-HC',obs,'exact permutation p',pperm,'possible assignments',len(vals))
    rows=[]
    for ct in sorted(P.Cell_Type.unique()):
        q=P[P.Cell_Type==ct]; oa=q[q.Disease=='OA'].CTSS_logCPM; co=q[q.Disease=='Control'].CTSS_logCPM
        u,p=stats.mannwhitneyu(oa,co,alternative='two-sided')
        rows.append(dict(celltype=ct,mean_OA=oa.mean(),mean_HC=co.mean(),delta=oa.mean()-co.mean(),p=p))
    print(pd.DataFrame(rows).round(4).to_string(index=False))

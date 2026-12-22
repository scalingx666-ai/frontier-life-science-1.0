import h5py, numpy as np, pandas as pd, scipy.sparse as sp, glob, os, gzip, json
from scipy import stats
from statsmodels.stats.multitest import multipletests
files=sorted(glob.glob('/app/data/h5/*.h5'))
pairs={}
for f in files:
    b=os.path.basename(f)
    if 'Control' in b: continue
    key=b.split('_')[1].split('.')[0].split('-')[0]
    cond='NFT' if 'AT8' in b else 'NFTfree'
    pairs[(key,cond)]=f
print('AD pairs',sorted(pairs))
def load(f):
    h=h5py.File(f,'r'); g=h['matrix']
    genes=np.array([x.decode() for x in g['features/name'][:]])
    ids=np.array([x.decode() for x in g['features/id'][:]])
    shape=g['shape'][:]; data=g['data'][:]; indices=g['indices'][:]; indptr=g['indptr'][:]
    M=sp.csc_matrix((data,indices,indptr),shape=tuple(shape)).tocsr()
    h.close()
    return genes,ids,M
obj={k:load(f) for k,f in pairs.items()}
ref=obj[('1','NFTfree')] if ('1','NFTfree') in obj else obj[sorted(pairs)[0]]
genes,ids=ref[0],ref[1]
for k,(g,i,M) in obj.items():
    assert (g==genes).all(), (k,'gene mismatch')
print('genes',len(genes),'MAPT index',np.where(genes=='MAPT')[0])
rows=[]
for k,(g,i,M) in obj.items():
    pb=np.asarray(M.sum(axis=1)).ravel()
    ncells=M.shape[1]; genes_cell=np.diff(M.tocsc().indptr)
    umi_cell=np.asarray(M.sum(axis=0)).ravel()
    rows.append(dict(donor=k[0],cond=k[1],file=os.path.basename(pairs[k]),cells=ncells,total_umi=int(pb.sum()),genes_detected=int((pb>0).sum()),median_umi=float(np.median(umi_cell)),median_genes=float(np.median(genes_cell)),mapt_raw=int(pb[np.where(genes=='MAPT')[0][0]])))
Q=pd.DataFrame(rows).sort_values(['donor','cond'])
print(Q.to_string(index=False))
Q.to_csv('/app/analysis/tables/GSE129308_QC.csv',index=False)
PB=pd.DataFrame({f"{k[0]}_{k[1]}":np.asarray(M.sum(axis=1)).ravel() for k,(g,i,M) in obj.items()},index=genes)
CPM=PB/PB.sum(axis=0)*1e6
L=np.log2(CPM+1)
keep=(CPM>1).sum(axis=1)>=4
L=L[keep]
print('genes kept',L.shape)
donors=sorted(set(k[0] for k in pairs))
# donor-fixed-effects OLS: logCPM ~ NFT + donor dummies
cols=[f"{d}_NFT" for d in donors]+[f"{d}_NFTfree" for d in donors]
X=pd.DataFrame(0.0,index=cols,columns=['NFT']+[f'd{i}' for i in range(1,len(donors))])
X['NFT']=[1 if c.endswith('NFT') else 0 for c in cols]
for j,d in enumerate(donors[1:],1): X[f'd{j}']=[1 if c.startswith(d+'_') else 0 for c in cols]
Y=L[cols].values.T; Yc=Y-Y.mean(0)
B=np.linalg.lstsq(X.values,Yc,rcond=None)[0]
resid=Yc-X.values@B; dof=len(X)-X.shape[1]
se=np.sqrt((resid**2).sum(0)/dof*np.linalg.inv(X.values.T@X.values)[0,0])
t=B[0]/se; p=2*stats.t.sf(abs(t),dof); q=multipletests(np.nan_to_num(p,nan=1),method='fdr_bh')[1]
res=pd.DataFrame({'gene':L.index,'log2FC_NFT':B[0],'p':p,'q':q}).sort_values('p')
res.to_csv('/app/analysis/tables/GSE129308_NFT_DE.csv',index=False)
print('FDR<0.05',(q<0.05).sum(),'FDR<0.1',(q<0.1).sum(),'nominal p<0.01',(p<0.01).sum(),'expected',0.01*len(p))
print('TOP UP',res[res.log2FC_NFT>0].head(15).to_string(index=False))
print('TOP DOWN',res[res.log2FC_NFT<0].head(15).to_string(index=False))
for g in ['MAPT','SNAP25','SYT1','SYP','SV2B','NEFL','RBFOX3','MAP2','GFAP','AQP4','GSK3B','CDK5','APP','BACE1','PDE5A','PRKG1','DDIT3','STC2']:
    z=res[res.gene==g]
    if len(z): print('GENE',g,z[['log2FC_NFT','p','q']].to_dict('records'))
# GO enrichment among nominal NFT-associated genes
go={}
with gzip.open('/app/data/goa_human.gaf.gz','rt') as fh:
    for l in fh:
        if l.startswith('!'): continue
        p=l.split('\t')
        if len(p)>4: go.setdefault(p[4],set()).add(p[2])
allgenes=set(L.index)
top=set(res[res.p<0.01].gene)
for gid,name in [('GO:0007268','chemical synaptic transmission'),('GO:0099505','synaptic vesicle cycle'),('GO:0048156','tau protein binding'),('GO:0005874','microtubule'),('GO:0006915','apoptotic process'),('GO:0034976','response to ER stress'),('GO:0006099','tricarboxylic acid cycle'),('GO:0006120','mitochondrial electron transport NADH to ubiquinone')]:
    s=go.get(gid,set())&allgenes; k=len(s&top); n=len(s); K=len(top); N=len(allgenes)
    print('GO',gid,name,'n',n,'top',k,'exp',round(K*n/N,1),'p',round(stats.hypergeom.sf(k-1,N,K,n),5))

import tarfile,gzip,sys,time,os
import numpy as np,pandas as pd
which=sys.argv[1]; out='/app/analysis/oa'+which; os.makedirs(out,exist_ok=True)
sel=['CTSS','MMP1','MMP3','MMP9','MMP13','ADAMTS4','ADAMTS5','COL10A1','RUNX2','IL1B','TNF','CXCL8','CCL2','CTSB','CTSL','SOX9','COL2A1','ACAN','PRG4','COMP','COL9A1','COL11A1','COL11A2','COL1A1','COL3A1','MMP14','MMP2','HIF1A','CHI3L1','CHI3L2','SOD2','HMOX1','CD14','PTPRC','CD68','LYZ','COL1A2','FN1','CD44','TNFRSF1B','ZEB1','CDKN1A','CDKN2A']
if which=='255460':
    meta=pd.read_csv('/app/data/GSE255460_metadata.csv.gz',index_col=0)
    # matrix columns use '.' for the seurat suffix separator '-'
    colmap=None
    tf=tarfile.open('/app/data/GSE255460_sc_counts.txt.tar.gz','r:gz')
    f=tf.extractfile('sc_counts.txt')
    delim='\t'; skip_total=True
else:
    meta=pd.read_csv('/app/data/GSE324993_cell_annotation.txt.gz',sep='\t',skiprows=4,names=['Cell_Label','Cell_Type'],index_col=0)
    meta.index.name=None; meta['Cell_Type']=meta.Cell_Type.astype(str)
    colmap={c:c for c in meta.index}
    f=gzip.open('/app/data/GSE324993_counts_matrix.csv.gz','rb')
    delim=','; skip_total=False
print('metadata',meta.shape,flush=True)
t0=time.time(); rows={}; cols=None; totals=np.zeros(0,dtype=np.float64); nline=0
for bline in f:
    if cols is None:
        cols=[c.strip() for c in bline.decode().strip().split(delim)]
        print('matrix columns',len(cols),'first',cols[:3],flush=True)
        if which=='255460':
            norm=lambda c: (lambda p,rest: ('10XS4' if p=='X10XS4' else p)+'.'+rest.rsplit('.',1)[0]+'-'+rest.rsplit('.',1)[1])(*c.split('.',1))
            mapped=[norm(c) for c in cols]; mismatch=sum(c not in meta.index for c in mapped)
            print('columns missing metadata',mismatch,flush=True); assert mismatch==0
            cols=mapped
        else:
            norm=lambda c:c; mismatch=sum(c not in colmap for c in cols)
            print('columns missing metadata',mismatch,flush=True); assert mismatch==0
        totals=np.zeros(len(cols),dtype=np.float64)
        continue
    nline+=1
    parts=bline.split(delim.encode() if isinstance(delim,str) else delim,1)
    gene=parts[0].decode().strip().strip('"')
    vals=np.fromstring(parts[1].decode(),sep=delim,dtype=np.float32)
    if not skip_total: totals+=vals
    if gene in sel:
        print('selected',gene,'line',nline,'sum',vals.sum(),'detected',(vals>0).mean(),flush=True)
        rows[gene]=vals
    if nline%5000==0: print('lines',nline,'elapsed',round(time.time()-t0,1),flush=True)
print('done lines',nline,'elapsed',round(time.time()-t0,1),'selected genes',len(rows),flush=True)
G=sorted(rows); M=np.vstack([rows[g] for g in G])
np.save(out+'/selected_counts.npy',M); pd.Series(G).to_csv(out+'/selected_genes.txt',index=False,header=False)
pd.Series(cols).to_csv(out+'/matrix_columns.txt',index=False,header=False)
meta.to_csv(out+'/metadata.csv')
if not skip_total: np.save(out+'/total_counts.npy',totals)
print('saved matrix',M.shape,'elapsed',round(time.time()-t0,1),flush=True)

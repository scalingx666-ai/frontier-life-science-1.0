import os,glob,re,json,gzip,csv
import numpy as np,pandas as pd,h5py
from scipy.sparse import csr_matrix
root='/app/data/raw/GSE352490'
soft=open('/app/analysis/logs/GSE352490_family.soft').read().splitlines()
# parse sample blocks
meta={}; cur=None
for l in soft:
 if l.startswith('^SAMPLE'): cur=l.split(' = ')[1]; meta[cur]={}
 elif cur and l.startswith('!Sample_title'): meta[cur]['title']=l.split(' = ',1)[1]
 elif cur and l.startswith('!Sample_characteristics'):
  k,v=l.split(' = ',1)[1].split(': ',1); meta[cur][k]=v
rows=[]
for gsm,d in meta.items():
 donor=re.search(r',\s*(\S+)\s*$',d['title']).group(1)
 rows.append(dict(gsm=gsm,donor=donor,late=d['late stage'],age=float(d.get('age',np.nan)),sex=d['Sex'],block=d['slide block']))
sample=pd.DataFrame(rows).sort_values('gsm').reset_index(drop=True)
sample['late_pos']=sample.late.ne('LATE 0')
print('samples\n',sample.to_string(index=False))
# identify files
hs=sorted(glob.glob(root+'/*cell_feature_matrix.h5')); cs=sorted(glob.glob(root+'/*cell_metadata.csv.gz'))
print('n h5',len(hs),'n csv',len(cs))
features=None; allpb=[]; cellpbs={}; rec=[]
for i,h5path in enumerate(hs):
 base=os.path.basename(h5path); gsm=base.split('_')[0]; donor=sample.set_index('gsm').loc[gsm,'donor']
 cpath=glob.glob(root+'/'+gsm+'_'+donor.replace('-','_')+'_cell_metadata.csv.gz')[0]
 with h5py.File(h5path) as f:
  m=f['matrix']; names=np.array([x.decode() for x in m['features/name'][:]]); barcodes=np.array([x.decode() for x in m['barcodes'][:]])
  shape=m['shape'][()]; X=csr_matrix((m['data'][()],m['indices'][()],m['indptr'][()]),shape=(shape[1],shape[0])).T
 cd=pd.read_csv(cpath).set_index('cell_id')
 cd=cd.reindex(barcodes); qc=cd.qc_pass.fillna(False).astype(bool).to_numpy()
 if features is None: features=names
 else: assert np.array_equal(features,names)
 pb=np.asarray(X[:,qc].sum(axis=1)).ravel()
 allpb.append(pb)
 ct=cd.celltype.fillna('').astype(str).to_numpy(); reliable=cd.celltype_depth_ok_nCount_ge6.fillna(False).astype(bool).to_numpy()
 for typ in sorted(set(ct[qc & reliable & (ct!='')])):
  sel=qc & reliable & (ct==typ)
  cellpbs.setdefault(typ,[]).append((donor,np.asarray(X[:,sel].sum(axis=1)).ravel()))
 rec.append(dict(gsm=gsm,donor=donor,n_cells=X.shape[1],n_qc=qc.sum(),n_reliable_ct=(qc&reliable&(ct!='')).sum(),panel_counts=pb.sum(),cryptic_STMN2=pb[names=='CE_STMN2'][0],IFITM3=pb[names=='IFITM3'][0],OAS3=pb[names=='OAS3'][0],STAT3=pb[names=='STAT3'][0],B2M=pb[names=='B2M'][0]))
 print(i+1,donor,'cells',X.shape[1],'qc',qc.sum(),'counts',pb.sum(),'cryptic',pb[names=='CE_STMN2'][0])
pb=np.vstack(allpb); qcinfo=pd.DataFrame(rec); sample=sample.merge(qcinfo,on=['gsm','donor'])
os.makedirs('/app/analysis/tables',exist_ok=True)
sample.to_csv('/app/analysis/tables/gse352490_donors.csv',index=False)
np.savez_compressed('/app/analysis/tables/gse352490_pseudobulk.npz',features=features,pseudobulk=pb,donors=sample.donor.to_numpy())
ctdata={}
for typ,lst in cellpbs.items(): ctdata[typ]=np.vstack([x[1] for x in lst]); print('celltype',typ,'donors',len(lst),'counts',ctdata[typ].sum())
np.savez_compressed('/app/analysis/tables/gse352490_celltype_pseudobulk.npz',features=features,**ctdata)
print('TOTAL QC cells',sample.n_qc.sum(),'total counts',pb.sum())

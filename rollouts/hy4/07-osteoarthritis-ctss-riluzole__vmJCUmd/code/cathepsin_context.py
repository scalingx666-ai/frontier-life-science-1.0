import numpy as np,pandas as pd
for ds in ['255460','324993']:
 d=f'/app/analysis/oa{ds}';G=pd.read_csv(d+'/selected_genes.txt',header=None)[0].tolist();cols=pd.read_csv(d+'/matrix_columns.txt',header=None)[0].tolist()
 M=np.load(d+'/selected_counts.npy');meta=pd.read_csv(d+'/metadata.csv',index_col=0).loc[cols].copy()
 tot=meta.nCount_RNA.to_numpy(float) if ds=='255460' else np.load(d+'/total_counts.npy')
 gi={g:i for i,g in enumerate(G)}
 ct=meta.celltype.astype(str) if ds=='255460' else meta.Cell_Type.astype(str).str.extract(r'^([A-Za-z0-9]+)')[0]
 dis=meta.trait.astype(str) if ds=='255460' else np.where(meta.index.str.startswith('HC'),'Control','OA')
 print('\n',ds,'mean CP10K by disease')
 for g in ['CTSS','CTSB','CTSL']:
  x=M[gi[g]]/tot*1e4; print(g,'OA',round(x[dis=='OA'].mean(),3),'Control',round(x[dis=='Control'].mean(),3),'detection OA',round((x[dis=='OA']>0).mean(),3))
 if ds=='255460':
  for c in ['InfC','preInfC','FC','RegC']:
   a=ct==c; print(c,[(g,round((M[gi[g],a]/tot[a]*1e4).mean(),2),round(((M[gi[g],a]/tot[a]*1e4)>0).mean(),2)) for g in ['CTSS','CTSB','CTSL']])

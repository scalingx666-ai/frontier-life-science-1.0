import pandas as pd,numpy as np,subprocess
from scipy import stats
files={'DPA':'data/GSE216835_DPA.exon.cnts.txt.gz','MTN':'data/GSE216835_MTN.exon.cnts.txt.gz'}
for name,f in files.items():
 header=subprocess.run(f"gzip -dc {f} | head -1",shell=True,capture_output=True,text=True,check=True).stdout
 ncol=len(header.rstrip('\n').split('\t'))
 raw=subprocess.run(f"gzip -dc {f} | awk -F'\\t' 'NF=={ncol} || NR==1'",shell=True,capture_output=True,text=True,check=True).stdout
 import io
 d=pd.read_csv(io.StringIO(raw),sep='\t',index_col=0).groupby(level=0).sum()
 lib=d.sum(); cpm=d.div(lib,axis=1)*1e6
 print('\nDATASET',name,'genes',d.shape[0],'cells',d.shape[1],'median library',lib.median(),'min',lib.min(),'max',lib.max())
 genes=['Hrh1','Hrh2','Hrh3','Hrh4','Hdc','Hnmt','Tubb3','Snap25','Prph','Nefl','Calca','Trpv1','Scn10a','Piezo2','Pecam1','Cdh5','Cpa3','Fcer1a','Ptprc']
 rows=[]
 for g in genes:
  if g in d.index:
   v=d.loc[g]; rows.append([g,int(v.sum()),int((v>0).sum()),round(100*(v>0).mean(),1),round(cpm.loc[g].mean(),2),round(cpm.loc[g].median(),2)])
 print(pd.DataFrame(rows,columns=['gene','sum','cells_detected','pct_cells','mean_CPM','median_CPM']).to_string(index=False))
 if 'Hrh1' in d.index:
  h=cpm.loc['Hrh1']; print('Hrh1 CPM quantiles',h.quantile([0,.25,.5,.75,.9,.95,1]).round(2).to_dict())
  # correlation between Hrh1 CPM and neuronal marker module CPM per cell
  markers=[g for g in ['Tubb3','Snap25','Prph','Nefl','Scn10a'] if g in cpm.index]
  score=np.log1p(cpm.loc[markers]).mean()
  r,p=stats.spearmanr(h,score)
  print('neuronal-marker log1p-CPM score vs Hrh1 Spearman rho',round(r,3),'p',p)
  # rank among all genes mean CPM
  rank=(cpm.mean(axis=1)>h.mean()).mean()
  print('Hrh1 mean CPM percentile among genes',round(100*(1-rank),1))

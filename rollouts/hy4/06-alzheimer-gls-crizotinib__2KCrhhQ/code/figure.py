import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
L=pd.read_csv('tables/gse106241_gene_log2.csv',index_col=0); M=pd.read_csv('tables/gse106241_meta.csv',index_col=0)
L2=pd.read_pickle('gse125583_log2.pkl'); M2=pd.read_csv('tables/gse125583_meta.csv',index_col=0)
fig,ax=plt.subplots(1,2,figsize=(10,4))
a=ax[0]; a.scatter(M.braak+np.random.default_rng(1).normal(0,.08,len(M)),L.loc['GLS'][M.index],alpha=.7)
z=np.polyfit(M.braak,L.loc['GLS'][M.index],1); xs=np.array([0,6]); a.plot(xs,np.polyval(z,xs),'r-')
a.set_xlabel('Braak stage (GSE106241, n=60)');a.set_ylabel('GLS log2 expression');a.set_title('temporal cortex exon array')
b=ax[1]; b.scatter(M2.braak+np.random.default_rng(2).normal(0,.08,len(M2)),L2.loc['GLS'][M2.index],alpha=.5)
z=np.polyfit(M2.braak,L2.loc['GLS'][M2.index],1); xs=np.array([1,6]); b.plot(xs,np.polyval(z,xs),'r-')
b.set_xlabel('Braak stage (GSE125583, n=287)');b.set_ylabel('GLS log2(nRPKM+1)');b.set_title('fusiform gyrus RNA-seq')
fig.tight_layout(); fig.savefig('figures/gls_vs_braak.png',dpi=130)
print('wrote figures/gls_vs_braak.png')

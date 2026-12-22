import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
T='/app/analysis/tables/'
e=pd.read_csv(T+'eqtl_r8_GTEx10_blood.IL4R.tsv',sep='\t')
g=pd.read_csv(T+'asthma_GBMI.chr16.tsv',sep='\t')
e=e[(e.position>=27200000)&(e.position<=27600000)]; g=g[(g.base_pair_location>=27200000)&(g.base_pair_location<=27600000)]
fig,ax=plt.subplots(2,1,figsize=(10,6),sharex=True)
ax[0].scatter(e.position,-np.log10(e.pvalue),s=3,c='#2b6cb0'); ax[0].set_ylabel('IL4R eQTL (blood)\n-log10 p')
ax[1].scatter(g.base_pair_location,-np.log10(g.p_value),s=3,c='#c53030'); ax[1].set_ylabel('Asthma (GBMI)\n-log10 p')
ax[1].set_xlabel('chr16 position (GRCh38)')
for a in ax: a.axvspan(27313462,27365558,color='grey',alpha=.15)
fig.suptitle('IL4R locus: eQTL (top) and asthma GWAS (bottom)')
fig.tight_layout(); fig.savefig('/app/analysis/figures/IL4R_locus_zoom.png',dpi=130)
print('saved figure')

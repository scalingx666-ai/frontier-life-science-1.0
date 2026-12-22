import pandas as pd
d=pd.read_csv('/app/analysis/data/gnomad.v4.1.constraint_metrics.tsv',sep='\t')
x=d[(d.gene=='SLC5A2')&(d.transcript=='ENST00000330498')].iloc[0]
for c in ['gene','transcript','lof_hc_lc.obs','lof_hc_lc.exp','lof_hc_lc.oe','lof_hc_lc.pLI','lof.oe_ci.upper','lof.oe_ci.upper_bin_decile','mis.oe']:print(c,x[c])

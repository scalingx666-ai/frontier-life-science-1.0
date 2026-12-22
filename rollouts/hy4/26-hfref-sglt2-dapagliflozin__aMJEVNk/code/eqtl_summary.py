import gzip,pandas as pd
p='/app/analysis/data/Kidney_Cortex.v8.egenes.txt.gz'
d=pd.read_csv(p,sep='\t')
x=d[d.gene_name=='SLC5A2'].iloc[0]
for c in ['gene_id','num_var','variant_id','tss_distance','rs_id_dbSNP151_GRCh38p7','maf','minor_allele_samples','pval_nominal','slope','slope_se','pval_perm','pval_beta','qval']:print(c,x[c])
p2='/app/analysis/data/Kidney_Cortex.v8.signif_variant_gene_pairs.txt.gz'
s=pd.read_csv(p2,sep='\t');print('significant pairs',len(s),'SLC5A2 pairs',s.gene_id.astype(str).str.contains('ENSG00000140675').sum())

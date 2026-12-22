import gzip, numpy as np, pandas as pd, json, glob, os
D='/app/analysis/data'
genes=['SLC5A2','SLC5A1']
# median tissue TPMs
f=f'{D}/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz'
with gzip.open(f,'rt') as h:
 h.readline(); h.readline(); cols=h.readline().rstrip('\n').split('\t')[2:]
 vals={}
 for line in h:
  p=line.rstrip('\n').split('\t')
  if p[1] in genes: vals[p[1]]=np.array([float(x) for x in p[2:]])
med=pd.DataFrame(vals,index=cols)
print('GTEx v8 median TPM,',len(cols),'tissues')
for g in genes:
 x=med[g].values; tau=np.sum(1-x/np.max(x))/(len(x)-1)
 print('\n',g,'tau',round(tau,4),'max',round(x.max(),2),'sum',round(x.sum(),2),'frac-max',round(x.max()/x.sum(),4),'tissues>1',int((x>1).sum()),'tissues>0.1',int((x>0.1).sum()),'tissues=0',int((x==0).sum()))
 print(med[g].sort_values(ascending=False).head(10).round(3).to_string())
 print('heart/kidney:',med[g][['Heart - Left Ventricle','Heart - Atrial Appendage','Kidney - Cortex','Kidney - Medulla','Small Intestine - Terminal Ileum']].round(4).to_dict())
med.to_csv('/app/analysis/gtex_median_selected.tsv',sep='\t')
# sample-level TPM from per-tissue raw GCTs
rows=[]
for f in sorted(glob.glob(f'{D}/gene_tpm_2017-06-05_v8_*.gct.gz')):
 tissue=os.path.basename(f).replace('gene_tpm_2017-06-05_v8_','').replace('.gct.gz','')
 with gzip.open(f,'rt') as h:
  h.readline(); h.readline(); hdr=h.readline().rstrip('\n').split('\t'); samples=hdr[3:]
  for line in h:
   p=line.rstrip('\n').split('\t')
   if p[2] in genes:
    v=np.array([float(x) for x in p[3:]])
    rows.append(dict(gene=p[2],tissue=tissue,n=len(v),median=float(np.median(v)),mean=float(v.mean()),q25=float(np.quantile(v,.25)),q75=float(np.quantile(v,.75)),max=float(v.max()),frac_zero=float(np.mean(v==0)),frac_gt_0_1=float(np.mean(v>0.1)),frac_gt_1=float(np.mean(v>1))))
df=pd.DataFrame(rows).sort_values(['gene','tissue'])
print('\nSample-level tissue distributions:')
print(df.to_string(index=False,float_format=lambda x:f'{x:.4g}'))
df.to_csv('/app/analysis/gtex_sample_level_summary.tsv',sep='\t',index=False)
# Kidney cortex vs heart LV exact Mann-Whitney on sample-level values
def vec(tissue,gene):
 f=f'{D}/gene_tpm_2017-06-05_v8_{tissue}.gct.gz'
 with gzip.open(f,'rt') as h:
  h.readline();h.readline();h.readline()
  for line in h:
   p=line.rstrip('\n').split('\t')
   if p[2]==gene:return np.array([float(x) for x in p[3:]])
from scipy.stats import mannwhitneyu
for g in genes:
 a=vec('kidney_cortex',g); b=vec('heart_left_ventricle',g)
 print('\n',g,'kidney cortex n',len(a),'heart LV n',len(b),'MannWhitney U',mannwhitneyu(a,b,alternative='two-sided'),'median ratio',np.median(a)/max(np.median(b),1e-9))

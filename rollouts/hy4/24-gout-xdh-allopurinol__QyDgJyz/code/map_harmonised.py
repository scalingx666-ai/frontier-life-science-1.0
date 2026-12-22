import pysam,pandas as pd
u='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90319001-GCST90320000/GCST90319904/harmonised/GCST90319904.h.tsv.gz'
f=pysam.TabixFile(u)
x=pd.read_csv('/app/analysis/tables/urate_instruments_distance_clumped.tsv',sep='\t')
rows=[]
for _,r in x.iterrows():
 ch=str(r.chromosome);pos=int(r.base_pair_location); vid=str(r.variant_id)
 found=[]
 for z in f.fetch(ch,pos-30000,pos+30000):
  a=z.split('\t')
  if a[8]==vid: found.append(a)
 if len(found)==1:
  a=found[0]
  rows.append(dict(chromosome=a[0],pos=int(a[1]),effect_allele=a[2],other_allele=a[3],beta=float(a[4]),se=float(a[5]),eaf=float(a[6]),p=float(a[7]),variant_id=a[8],rsid=a[9],orig_chromosome=ch,orig_pos=pos,orig_vid=vid))
d=pd.DataFrame(rows);print('mapped',len(d),'of',len(x),'position shift median',(d.pos-d.orig_pos).median(),'min',(d.pos-d.orig_pos).min(),'max',(d.pos-d.orig_pos).max())
d.to_csv('/app/analysis/tables/urate_instruments_harmonised.tsv',sep='\t',index=False)
print(d.head(10).to_string(index=False))

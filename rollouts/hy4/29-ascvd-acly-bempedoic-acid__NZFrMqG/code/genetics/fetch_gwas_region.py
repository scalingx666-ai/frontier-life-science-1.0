import pysam, pandas as pd
urls={
 'LDL_GLGC':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90239001-GCST90240000/GCST90239658/harmonised/GCST90239658.h.tsv.gz',
 'CAD_Aragam':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132314/harmonised/GCST90132314.h.tsv.gz'}
for name,url in urls.items():
 f=pysam.TabixFile(url)
 # header from first 50KB of bgzip stream
 import requests,zlib
 b=requests.get(url,headers={'Range':'bytes=0-50000'}).content
 text=zlib.decompressobj(31).decompress(b).decode().splitlines()[0]
 cols=text.split('\t')
 rows=[x.split('\t') for x in f.fetch('17',41000000,43000000)]
 df=pd.DataFrame(rows,columns=cols)
 for c in ['base_pair_location','beta','standard_error','effect_allele_frequency','p_value']:
  df[c]=pd.to_numeric(df[c],errors='coerce')
 df.to_csv('/app/data/genetics/'+name+'_chr17_41-43Mb.tsv',sep='\t',index=False)
 print(name,'variants',len(df),'min p',df.p_value.min(),'n genomewide',(df.p_value<5e-8).sum())
 sub=df[(df.base_pair_location>=41866916-100000)&(df.base_pair_location<=41930551+100000)]
 print('ACLY +/-100kb n',len(sub),'minp',sub.p_value.min(),'gws',(sub.p_value<5e-8).sum())
 print(sub.nsmallest(15,'p_value')[['base_pair_location','effect_allele','other_allele','beta','standard_error','effect_allele_frequency','p_value','variant_id','rsid']].to_string(index=False))

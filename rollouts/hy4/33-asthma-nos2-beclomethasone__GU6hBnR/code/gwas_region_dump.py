import pysam,json
u='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90476001-GCST90477000/GCST90476024/harmonised/GCST90476024.h.tsv.gz'
t=pysam.TabixFile(u); rows=[]
for s in t.fetch('17',27705283,27850758):
 f=s.split('\t'); rows.append(f)
print('rows',len(rows)); json.dump(rows,open('gwas_nos2_region_rows.json','w'))

import requests,json,pysam
from scipy.stats import spearmanr
r=requests.get('https://gtexportal.org/api/v2/association/singleTissueEqtl',params={'gencodeId':'ENSG00000007171.16','tissueSiteDetailId':'Lung','datasetId':'gtex_v8','itemsPerPage':1000},timeout=60).json()
eq=r['data']; print('GTEx v8 NOS2 lung eQTLs',len(eq))
for x in eq: print(x)
u='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90476001-GCST90477000/GCST90476024/harmonised/GCST90476024.h.tsv.gz'
t=pysam.TabixFile(u); rows=[]
for x in eq:
 p=x['pos']; found=None
 for s in t.fetch('17',p-1,p+1):
  f=s.split('\t')
  if int(f[1])==p: found=f; break
 rows.append({'eqtl':x,'gwas':found})
print('\nAsthma GWAS matches')
for r_ in rows:
 if r_['gwas']: print(r_['eqtl']['snpId'],r_['eqtl']['pos'],'eQTL p',r_['eqtl']['pValue'],'NES',r_['eqtl'].get('nes'),'GWAS p',r_['gwas'][7],'OR',r_['gwas'][4],'rsid',r_['gwas'][8])
 else: print(r_['eqtl']['snpId'],'no GWAS match')
print('matched',sum(x['gwas'] is not None for x in rows),'/',len(rows))
json.dump(rows,open('gtex_nos2_eqtl_gwas_matches.json','w'),indent=1)

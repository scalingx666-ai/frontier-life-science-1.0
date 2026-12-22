import pysam,numpy as np,json,math
from scipy.stats import chi2
u='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90476001-GCST90477000/GCST90476024/harmonised/GCST90476024.h.tsv.gz'
t=pysam.TabixFile(u)
gene=(27755283,27800758); flank=50000; lo,hi=gene[0]-flank,gene[1]+flank
def region(chrom,a,b):
 rows=[]
 try:
  for s in t.fetch(str(chrom),max(0,a),b):
   f=s.split('\t')
   try: p=float(f[7])
   except: continue
   if not (0<p<=1): continue
   rows.append((int(f[1]),f[8] if len(f)>8 else '',f[2],f[3],float(f[4]),p))
 except ValueError: pass
 return rows
r=region(17,lo,hi); p=np.array([x[5] for x in r]); c2=chi2.isf(p,1)
print('NOS2 window chr17',lo,hi,'SNPs',len(p),'min_p',p.min(),'Bonferroni_p',min(1,p.min()*len(p)),'mean_chi2',c2.mean(),'max_chi2',c2.max())
idx=np.argsort(p)[:5]
for i in idx: print(' top',r[i])
rng=np.random.default_rng(20261220); lengths={str(c):t.contigs.index(str(c)) for c in range(1,23)}
lengths={'1':248956422,'2':242193529,'3':198295559,'4':190214555,'5':181538259,'6':170805979,'7':159345973,'8':145138636,'9':138394717,'10':133797422,'11':135086622,'12':133275309,'13':114364328,'14':107043718,'15':101991189,'16':90338345,'17':83257441,'18':80373285,'19':58617616,'20':64444167,'21':46709983,'22':50818468}
width=hi-lo; qmin=[]; qmean=[]
attempts=0
while len(qmin)<200 and attempts<600:
 attempts+=1; c=rng.choice(list(lengths)); a=int(rng.uniform(0,max(1,lengths[c]-width))); b=a+width
 if c=='17' and not (b<lo or a>hi): continue
 rr=region(c,a,b)
 if len(p)*0.5<=len(rr)<=len(p)*2 and len(rr)>20:
  pp=np.array([x[5] for x in rr]); qmin.append(pp.min()); qmean.append(chi2.isf(pp,1).mean())
print('matched random windows',len(qmin),'attempts',attempts,'median SNP count',np.median([x for x in qmin]) if qmin else None)
qmin=np.array(qmin); qmean=np.array(qmean)
emp_min=(1+(qmin<=p.min()).sum())/(1+len(qmin)); emp_mean=(1+(qmean>=c2.mean()).sum())/(1+len(qmean))
print('empirical p(min_p)',emp_min,'empirical p(mean_chi2)',emp_mean,'random min_p quantiles',np.quantile(qmin,[0,.05,.25,.5,.75,1]))
out={'window':[lo,hi],'n_snp':len(p),'min_p':float(p.min()),'bonferroni_p':float(min(1,p.min()*len(p))),'mean_chi2':float(c2.mean()),'top':[{'pos':r[i][0],'rsid':r[i][1],'p':r[i][5],'effect':r[i][4]} for i in idx],'matched_random_windows':len(qmin),'empirical_p_min_p':float(emp_min),'empirical_p_mean_chi2':float(emp_mean)}
json.dump(out,open('gwas_nos2_region.json','w'),indent=1)

import pysam,numpy as np,json,os,sys
u='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90476001-GCST90477000/GCST90476024/harmonised/GCST90476024.h.tsv.gz'
lengths={'1':248956422,'2':242193529,'3':198295559,'4':190214555,'5':181538259,'6':170805979,'7':159345973,'8':145138636,'9':138394717,'10':133797422,'11':135086622,'12':133275309,'13':114364328,'14':107043718,'15':101991189,'16':90338345,'17':83257441,'18':80373285,'19':58617616,'20':64444167,'21':46709983,'22':50818468}
lo,hi=27705283,27850758; width=hi-lo; target=1026
def region(chrom,a,b):
 t=pysam.TabixFile(u); rows=[]; err=sys.stderr; sys.stderr=open(os.devnull,'w')
 try:
  for s in t.fetch(chrom,a,b):
   f=s.split('\t')
   try: p=float(f[7])
   except: continue
   if 0<p<=1: rows.append(p)
 finally: sys.stderr.close(); sys.stderr=err; t.close()
 return np.array(rows)
rng=np.random.default_rng(20261220); vals=[]; attempts=0
while len(vals)<100 and attempts<300:
 attempts+=1; c=rng.choice(list(lengths)); a=int(rng.uniform(0,max(1,lengths[c]-width))); b=a+width
 if c=='17' and not (b<lo or a>hi): continue
 pp=region(c,a,b)
 if target*0.5<=len(pp)<=target*2 and len(pp)>20: vals.append((len(pp),pp.min(),pp.mean()))
 print('.',end='',flush=True)
print('\nwindows',len(vals),'attempts',attempts)
mins=np.array([x[1] for x in vals]); counts=np.array([x[0] for x in vals]); meanp=np.array([x[2] for x in vals])
print('SNP counts quantiles',np.quantile(counts,[0,.25,.5,.75,1]))
print('min_p quantiles',np.quantile(mins,[0,.05,.25,.5,.75,1]))
emp=(1+(mins<=0.001305).sum())/(1+len(mins))
print('empirical p observed min_p=0.001305',emp,'number random windows with smaller min_p',(mins<=0.001305).sum())
json.dump({'n_windows':len(vals),'attempts':attempts,'snp_count_quantiles':np.quantile(counts,[0,.25,.5,.75,1]).tolist(),'min_p_quantiles':np.quantile(mins,[0,.05,.25,.5,.75,1]).tolist(),'empirical_p':float(emp),'n_smaller':int((mins<=0.001305).sum())},open('gwas_random_windows.json','w'),indent=1)

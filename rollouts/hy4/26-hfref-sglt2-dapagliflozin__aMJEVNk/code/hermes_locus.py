import gzip,pandas as pd,numpy as np
f='/app/analysis/data/HERMES_HeartFailure.gz';lo,hi=31494323-500000,31502181+500000
rows=[];nall=0;ngws=0;pmin_global=(1,None)
with gzip.open(f,'rt') as h:
 hdr=h.readline().rstrip().split('\t')
 for line in h:
  p=line.rstrip('\n').split('\t');nall+=1;pv=float(p[8])
  if pv<5e-8:ngws+=1
  if pv<pmin_global[0]:pmin_global=(pv,p[0])
  if p[1]=='16' and lo<=int(p[2])<=hi:rows.append(p)
d=pd.DataFrame(rows,columns=hdr)
for c in ['BP','freq','b','se','p','N']:d[c]=pd.to_numeric(d[c])
print('all SNPs',nall,'genome-wide significant',ngws,'global min p',pmin_global)
print('SLC5A2 +/-500kb hg19',lo,hi,'SNPs',len(d),'min p',d.p.min(),'Bonferroni',0.05/len(d),'nominal p<0.05',int((d.p<.05).sum()),'expected',.05*len(d))
print(d.nsmallest(5,'p')[['SNP','BP','A1','A2','freq','b','se','p','N']].to_string(index=False))
print('within gene body',len(d[(d.BP>=31494323)&(d.BP<=31502181)]),'min p gene body',d[(d.BP>=31494323)&(d.BP<=31502181)].p.min() if len(d[(d.BP>=31494323)&(d.BP<=31502181)]) else None)
d.to_csv('/app/analysis/HERMES_SLC5A2_locus.tsv',sep='\t',index=False)

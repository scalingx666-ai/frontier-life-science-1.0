import pandas as pd,requests,json,time
from Bio.Seq import Seq
runs=pd.read_csv('/app/data/PRJNA1446216_runs.tsv',sep='\t')
# construct same junction 20-mer set
e13=open('/app/analysis/ensembl_23631704_23631808.txt').read().strip()
e14=open('/app/analysis/ensembl_23632526_23632600.txt').read().strip()
a2=open('/app/analysis/ensembl_133729451_133729510.txt').read().strip()
K=20; kmers={}
for label,left in [('e13a2',e13),('e14a2',e14)]:
 fusion=left+a2; i=len(left)
 for start in range(i-K+1,i):
  kmer=fusion[start:start+K]; kmers[kmer]=label; kmers[str(Seq(kmer).reverse_complement())]=label+':RC'
out=[]
for acc in runs.run_accession:
 j=requests.get('https://trace.ncbi.nlm.nih.gov/Traces/sra-reads-be/run',params={'acc':acc,'retstart':1,'retmax':1},timeout=30).json()
 read=j['spots'][0]['READ']
 hits=sorted(set(kmers[k] for k in kmers if k in read))
 bcrmatch=max((len(e13[:i]) for i in range(1,len(e13)) if read.startswith(e13[len(e13)-i:])),default=0)
 out.append((acc,j['spots'][0]['NAME'],len(read),hits,read))
open('/app/analysis/sanger_fusion_reads.fasta','w').write(''.join(f'>{a} {n} hits={hits}\n{read}\n' for a,n,l,hits,read in out))
print('runs',len(out),'reads with fusion-junction 20-mer',sum(bool(x[3]) for x in out))
from collections import Counter
print('junction types',Counter(tuple(sorted(set(y.split(':')[0] for y in x[3]))) for x in out))
print('read lengths',Counter(x[2] for x in out))
for a,n,l,hits,read in out[:10]: print(a,n,l,hits,read[:80])

import sys,time,requests,concurrent.futures as cf
from Bio import SeqIO
from Bio.Seq import Seq
seqs={r.id:str(r.seq).upper() for r in SeqIO.parse('/app/data/BCR_ABL1_transcripts.fasta','fasta')}
normal=[seqs['NM_004327.4'],seqs['NM_005157.6']]
# GRCh37 Ensembl exon ends/start from REST: BCR exon rank13 ends 23631808, rank14 ends 23632600; ABL1 exon2 starts 133729451
e13=open('/app/analysis/ensembl_23631704_23631808.txt').read().strip()
e14=open('/app/analysis/ensembl_23632526_23632600.txt').read().strip()
a2=open('/app/analysis/ensembl_133729451_133729510.txt').read().strip()
print('BCR e13 terminal',e13,'\nBCR e14 terminal',e14,'\nABL1 a2 initial',a2,flush=True)
K=20; kmers={}
for label,left in [('e13a2',e13),('e14a2',e14)]:
 fusion=left+a2; i=len(left)
 for start in range(i-K+1,i-7):
  kmer=fusion[start:start+K]; rc=str(Seq(kmer).reverse_complement())
  if not all(kmer not in x and rc not in x for x in normal): continue
  kmers[kmer]=f'{label}:{start-i}'; kmers[rc]=f'{label}:{start-i}:RC'
print('junction 20-mers',len(kmers),'forward',len(kmers)//2,flush=True)
base='https://trace.ncbi.nlm.nih.gov/Traces/sra-reads-be/run'
def fetch(args):
 acc,start,n=args
 for attempt in range(4):
  try:
   r=requests.get(base,params={'acc':acc,'retstart':start,'retmax':n},timeout=90)
   j=r.json(); hits=[]
   for sp in j['spots']:
    read=sp.get('READ','')
    matches=[(k,kmers[k]) for k in kmers if k in read]
    if matches: hits.append((sp['SPOT_ID'],read,matches))
   return len(j['spots']),hits,[]
  except Exception as e:
   if attempt==3:return 0,[],[str(e)]
   time.sleep(2+attempt)
def scan(acc,nspots,workers=10):
 tasks=[(acc,1+i*10000,10000) for i in range(nspots//10000)]
 out=[]; errs=[]; total=0; t=time.time()
 with cf.ThreadPoolExecutor(max_workers=workers) as ex:
  for n,hits,err in ex.map(fetch,tasks): total+=n; out.extend(hits); errs.extend(err)
 print(f'{acc}: scanned {total}/{nspots} spots in {time.time()-t:.1f}s; junction-positive {len(out)} = {len(out)/total if total else 0:.3g}; errors {len(errs)}',flush=True)
 for spot,read,matches in out[:30]: print('  SPOT',spot,'matches',matches[:4],'read',read[:230],flush=True)
 return total,out
if __name__=='__main__':
 n=int(sys.argv[1])
 for acc in sys.argv[2:]: scan(acc,n)

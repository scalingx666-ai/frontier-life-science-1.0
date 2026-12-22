import sys,time,requests,concurrent.futures as cf
from Bio import SeqIO
from Bio.Seq import Seq
seqs={r.id:str(r.seq).upper() for r in SeqIO.parse('/app/data/BCR_ABL1_transcripts.fasta','fasta')}
normal=[seqs['NM_004327.4'],seqs['NM_005157.6']]
fusions={k:v for k,v in seqs.items() if not k.startswith('NM_')}
K=20
kmers={}
for name,s in fusions.items():
 pos=[i for i in range(K,len(s)-K) if s[i-30:i] in normal[0] and s[i:i+30] in normal[1]]
 for i in pos:
  for start in range(i-K+1,i):
   kmer=s[start:start+K]
   rc=str(Seq(kmer).reverse_complement())
   if all(kmer not in x and rc not in x for x in normal):
    kmers[kmer]=f'{name}:{i}:{start}'
    kmers[rc]=f'{name}:{i}:{start}:RC'
print('junction kmers',len(kmers),'unique forward',sum(1 for k in kmers if not k.endswith(':RC')),flush=True)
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
   if attempt==3: return 0,[],[str(e)]
   time.sleep(2+attempt)
def scan(acc,nspots,workers=10):
 tasks=[(acc,1+i*10000,10000) for i in range(nspots//10000)]
 out=[]; errs=[]; total=0
 t=time.time()
 with cf.ThreadPoolExecutor(max_workers=workers) as ex:
  for n,hits,err in ex.map(fetch,tasks):
   total+=n; out.extend(hits); errs.extend(err)
 print(f'\n{acc}: requested {nspots}, scanned {total} spots in {time.time()-t:.1f}s; junction-positive spots {len(out)} / {total} = {len(out)/total if total else 0:.3g}; errors {len(errs)}',flush=True)
 for spot,read,matches in out[:20]: print('  SPOT',spot,'matches',matches[:4],'read',read[:230],flush=True)
 return total,out
if __name__=='__main__':
 nspots=int(sys.argv[1])
 for acc in sys.argv[2:]: scan(acc,nspots)

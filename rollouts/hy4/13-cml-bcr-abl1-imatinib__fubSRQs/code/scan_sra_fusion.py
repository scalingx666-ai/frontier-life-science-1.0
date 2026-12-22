import sys,json,time,requests,concurrent.futures as cf
from Bio import SeqIO
from Bio.Seq import Seq
seqs={r.id:str(r.seq).upper() for r in SeqIO.parse('/app/data/BCR_ABL1_transcripts.fasta','fasta')}
bcr=seqs['NM_004327.4']; abl=seqs['NM_005157.6']
fusions={k:v for k,v in seqs.items() if not k.startswith('NM_')}
# Build 16-mers spanning BCR|ABL1 exon junctions, absent from either normal transcript
K=16
kmers={}
for name,s in fusions.items():
 # find junction by exact BCR suffix / ABL1 prefix overlap (maximize flanking exact 30-mers)
 best=(0,0)
 for i in range(K,len(s)-K):
  l=s[i-30:i] in bcr; r=s[i:i+30] in abl
  if l and r: best=(i,60)
  if best[1]==60: break
 if best[1]<60: continue
 i=best[0]
 for start in range(i-K+1,i):
  kmer=s[start:start+K]
  if kmer not in bcr and kmer not in abl:
   kmers[kmer]=name+':'+str(start)
   kmers[str(Seq(kmer).reverse_complement())]=name+':'+str(start)+':RC'
print('junction kmers',len(kmers)//2,'forward',len([k for k in kmers if not k.endswith(':RC')]),flush=True)
base='https://trace.ncbi.nlm.nih.gov/Traces/sra-reads-be/run'
def fetch(args):
 acc,start,n=args
 for attempt in range(3):
  try:
   r=requests.get(base,params={'acc':acc,'retstart':start,'retmax':n},timeout=60)
   j=r.json()
   hits=[]
   for sp in j['spots']:
    read=sp.get('READ','')
    matches=[(k,kmers[k]) for k in kmers if k in read]
    if matches: hits.append((sp['SPOT_ID'],read,matches))
   return len(j['spots']),hits
  except Exception as e:
   if attempt==2: return 0,[('ERROR',str(e),[])]
   time.sleep(2)
def scan(acc,nspots):
 tasks=[(acc,1+i*10000,10000) for i in range(nspots//10000)]
 out=[]
 with cf.ThreadPoolExecutor(max_workers=8) as ex:
  for total,hits in ex.map(fetch,tasks):
   out.extend(hits)
 print('\n',acc,'spots requested',nspots,'spots scanned',sum(1 for h in out if h[0]!='ERROR'),'junction-positive spots',len([h for h in out if h[0]!='ERROR']),flush=True)
 print('example matches:')
 for spot,read,matches in out[:10]: print(' ',spot,matches[:3],read[:220],flush=True)
 return out
if __name__=='__main__':
 for acc in sys.argv[1:]: scan(acc,100000)

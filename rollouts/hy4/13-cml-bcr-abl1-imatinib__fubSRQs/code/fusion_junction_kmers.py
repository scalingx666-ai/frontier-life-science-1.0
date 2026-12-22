from Bio import SeqIO
from Bio.Seq import Seq
seqs={r.id:str(r.seq).upper() for r in SeqIO.parse('/app/data/BCR_ABL1_transcripts.fasta','fasta')}
bcr=seqs['NM_004327.4']; abl=seqs['NM_005157.6']
def best_junction(s,bcr,abl):
 best=(0,None,0,0)
 for i in range(1,len(s)):
  l=0
  while l<min(i,len(bcr)) and s[i-l-1:i] in bcr: l+=1
  r=0
  while r<len(s)-i and s[i:i+r+1] in abl: r+=1
  if l+r>best[0]: best=(l+r,i,l,r)
 return best
for name,s in seqs.items():
 if name.startswith('NM_'): continue
 score,i,l,r=best_junction(s,bcr,abl)
 print(name,'len',len(s),'best BCR|ABL1 junction score',score,'pos',i,'left',l,'right',r,'context',s[max(0,i-20):min(len(s),i+20)])
 # multiple 25-mers spanning the junction; check absence from normal transcripts
 for k in range(max(0,i-24),min(len(s)-24,i+1)):
  kmer=s[k:k+25]
  if kmer not in bcr and kmer not in abl:
   print('  novel25',k+1,kmer)

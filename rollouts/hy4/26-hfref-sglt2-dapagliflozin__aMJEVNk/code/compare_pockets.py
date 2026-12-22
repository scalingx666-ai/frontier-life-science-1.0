import requests, io, json
from Bio import SeqIO, Align
from Bio.Align import PairwiseAligner
import numpy as np
s2=str(next(SeqIO.parse(io.StringIO(requests.get('https://rest.uniprot.org/uniprotkb/P31639.fasta',timeout=30).text),'fasta')).seq)
s1=str(next(SeqIO.parse(io.StringIO(requests.get('https://rest.uniprot.org/uniprotkb/P13866.fasta',timeout=30).text),'fasta')).seq)
al=PairwiseAligner(mode='global',match_score=2,mismatch_score=-1,open_gap_score=-8,extend_gap_score=-0.5).align(s2,s1)[0]
print('alignment score',al.score,'length',len(s2),len(s1)); print(al)
map21={}
for (a,b),(c,d) in zip(*al.aligned):
 for off in range(b-a): map21[a+off+1]=(c+off+1,s1[c+off],s2[a+off])
print('aligned positions',len(map21),'identity',sum(1 for k,v in map21.items() if v[1]==v[2]),'pct',round(100*sum(1 for k,v in map21.items() if v[1]==v[2])/len(map21),1))
contacts=json.load(open('/app/analysis/LE6_contacts_5A.json'))
res={}
for c in contacts:
 if c['dist']<=4.0:
  k=(c['res'],c['seq']); res.setdefault(k,[]).append(c['dist'])
print('\nSGLT2 <=4 A contact residues and SGLT1 aligned residue:')
for (name,num),d in sorted(res.items(),key=lambda x:x[0][1]):
 m=map21.get(num,('gap','-','?'))
 print(f'{name}{num:<4} mindist {min(d):.2f} -> SGLT1 {m[1]}{m[0] if m[0]!="gap" else "gap":<4} {"IDENTICAL" if m[1]==m[2] else "SUBSTITUTED"}')
print('\nSGLT2 <=4A contacts:',len(res),'mapped',sum(1 for k in res if k[1] in map21),'identical',sum(1 for k in res if k[1] in map21 and map21[k[1]][1]==map21[k[1]][2]))

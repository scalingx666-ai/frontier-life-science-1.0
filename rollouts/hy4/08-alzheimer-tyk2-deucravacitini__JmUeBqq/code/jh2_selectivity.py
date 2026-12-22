import json,requests,collections
from Bio.Align import PairwiseAligner,substitution_matrices
accs={'TYK2':'P29597','JAK1':'P23458','JAK2':'O60674','JAK3':'P52333'}
dom={'TYK2':(589,875),'JAK1':(583,855),'JAK2':(545,809),'JAK3':(521,781)}
seq={k:open('/app/analysis/logs/'+a+'.fasta').read().splitlines()[1] for k,a in accs.items()}
dseq={k:seq[k][a-1:b] for k,(a,b) in dom.items()}
contacts=[595,596,597,598,603,640,642,671,687,688,689,690,691,692,693,694,738,739,741,758,759]
polar=[642,688,690,738,758,597,687]
aligner=PairwiseAligner(); aligner.mode='global'; aligner.substitution_matrix=substitution_matrices.load('BLOSUM62'); aligner.open_gap_score=-11; aligner.extend_gap_score=-1; aligner.target_end_gap_score=0; aligner.query_end_gap_score=0
maps={}
for name,s in dseq.items():
 if name=='TYK2':continue
 aln=aligner.align(dseq['TYK2'],s)[0]
 a,b=aln.aligned # segments of aligned blocks; use aln.indices via alignment object
 # aln[0], aln[1] are aligned strings with dashes
 x,y=aln[0],aln[1]
 i=j=0; m={}
 for c1,c2 in zip(x,y):
  if c1!='-':
   pos=dom['TYK2'][0]+i
   if c2!='-': m[pos]=(dom[name][0]+j,c2)
   i+=1
  if c2!='-':j+=1
 maps[name]=m
 ident=sum(1 for p in contacts if p in m and m[p][1]==dseq['TYK2'][p-dom['TYK2'][0]])
 print(name,'domain',dom[name],'aligned TYK2 contacts',len([p for p in contacts if p in m]),'identical',ident,'identity',round(ident/len(contacts),3),'alignment_score',aln.score)
 print('  polar map:',[(p,m.get(p,('NA','-'))[1],dseq['TYK2'][p-dom['TYK2'][0]]) for p in polar])
 print('  all contacts:',[(p,dseq['TYK2'][p-dom['TYK2'][0]],m.get(p,('NA','-'))[1]) for p in contacts])

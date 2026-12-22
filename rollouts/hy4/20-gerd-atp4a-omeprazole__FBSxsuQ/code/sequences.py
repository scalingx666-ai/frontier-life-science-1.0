from Bio import SeqIO, Align
from Bio.SeqUtils.ProtParam import ProteinAnalysis
import re, json
files={'ATP4A_human':'/app/data/raw/P20648.fasta','ATP4A_pig':'/app/data/raw/P19156.fasta','ATP4B_human':'/app/data/raw/P51164.fasta','ATP4B_pig':'/app/data/raw/P18434.fasta'}
seqs={k:str(next(SeqIO.parse(v,'fasta')).seq) for k,v in files.items()}
out={}
for k,s in seqs.items():
 motifs={name:[m.start()+1 for m in re.finditer(pat,s)] for name,pat in {
  'DKTGT_phosphorylation':'DKTGT',
  'TGES_actuator':'TGES',
  'GDGVND_hinge':'GDGVND',
  'MITGD_P_domain':'M[IVL]TGD',
  'Nglyc_NxST':'N[^P][ST]',
 }.items()}
 out[k]={'length':len(s),'cys_count':s.count('C'),'cys_positions':[i+1 for i,c in enumerate(s) if c=='C'],'motifs':motifs,'MW':round(ProteinAnalysis(s).molecular_weight(),1)}
 print(k,'length',len(s),'Cys',s.count('C'),'motifs',motifs,'MW',out[k]['MW'])
aligner=Align.PairwiseAligner(); aligner.mode='global'; aligner.open_gap_score=-10; aligner.extend_gap_score=-0.5
aligner.substitution_matrix=Align.substitution_matrices.load('BLOSUM62')
for a,b in [('ATP4A_human','ATP4A_pig'),('ATP4B_human','ATP4B_pig')]:
 aln=aligner.align(seqs[a],seqs[b])[0]
 sa,sb=aln[0],aln[1]
 identical=sum(x==y for x,y in zip(sa,sb) if x!='-' and y!='-')
 aligned=sum(x!='-' and y!='-' for x,y in zip(sa,sb))
 print('identity',a,b,identical,'/',aligned,'=',round(100*identical/aligned,2),'%','score',aln.score)
 out[f'{a}_vs_{b}']={'identical':identical,'aligned':aligned,'pct_identity':100*identical/aligned}
json.dump(out,open('/app/analysis/tables/sequence_summary.json','w'),indent=1)

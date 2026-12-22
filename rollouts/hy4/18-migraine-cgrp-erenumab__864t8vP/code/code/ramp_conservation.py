import json
from Bio.Align import PairwiseAligner
from Bio.Align.substitution_matrices import load
def seq(p): return ''.join(open('/app/analysis/data/'+p+'.fasta').read().split('\n')[1:])
r1=seq('O60894'); others={'RAMP2':seq('RAMP2'),'RAMP3':seq('RAMP3')}
A=PairwiseAligner(); A.mode='global'; A.substitution_matrix=load('BLOSUM62'); A.open_gap_score=-10; A.extend_gap_score=-0.5
epi=[70,71,74,78,83,84]
print('RAMP1 epitope residues',[(i,r1[i-1]) for i in epi])
for g,s in others.items():
    aln=A.align(r1,s)[0]
    # map RAMP1 index -> aligned partner residue
    pairs={}
    for (a0,a1),(b0,b1) in zip(aln.aligned[0],aln.aligned[1]):
        for k in range(a1-a0): pairs[a0+k+1]=s[b0+k]
    ids=[(i,r1[i-1],pairs.get(i,'-')) for i in epi]
    print(g,'identity at epitope',sum(1 for i,a,b in ids if a==b),'/',len(epi),ids)
    print(g,'global identity over aligned ECD 26-106',sum(1 for i in range(26,107) if r1[i-1]==pairs.get(i,'-')),'/',81)

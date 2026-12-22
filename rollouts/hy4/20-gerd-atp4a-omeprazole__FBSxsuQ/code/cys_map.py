from Bio import SeqIO, Align
h=str(next(SeqIO.parse('/app/data/raw/P20648.fasta','fasta')).seq)
p=str(next(SeqIO.parse('/app/data/raw/P19156.fasta','fasta')).seq)
a=Align.PairwiseAligner();a.mode='global';a.open_gap_score=-10;a.extend_gap_score=-0.5;a.substitution_matrix=Align.substitution_matrices.load('BLOSUM62')
aln=a.align(h,p)[0]
print(aln)
# map human/pig positions from aligned blocks
mapping={}
for (hs,he),(ps,pe) in zip(aln.aligned[0],aln.aligned[1]):
 for off in range(he-hs): mapping[ps+off+1]=hs+off+1
for pos in [814,823,121]:
 print('pig',pos,p[pos-1],'-> human',mapping.get(pos),h[mapping[pos]-1] if pos in mapping else None)

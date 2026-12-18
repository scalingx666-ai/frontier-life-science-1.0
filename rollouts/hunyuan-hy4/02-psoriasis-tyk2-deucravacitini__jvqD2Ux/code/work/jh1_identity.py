from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
al=PairwiseAligner();al.mode='local';al.substitution_matrix=substitution_matrices.load('BLOSUM62');al.open_gap_score=-11;al.extend_gap_score=-1
bounds={'TYK2':(589,875,897,1176),'JAK1':(583,855,875,1153),'JAK2':(545,809,849,1124),'JAK3':(521,781,822,1111)}
acc={'TYK2':'P29597','JAK1':'P23458','JAK2':'O60674','JAK3':'P52333'}
S={g:str(SeqIO.read(f'raw/{a}.fasta','fasta').seq) for g,a in acc.items()}
for g in ['JAK1','JAK2','JAK3']:
    row=[]
    for d in [0,1]:
        a0,a1=bounds['TYK2'][2*d:2*d+2]; b0,b1=bounds[g][2*d:2*d+2]
        x,y=S['TYK2'][a0-1:a1],S[g][b0-1:b1]; aln=al.align(x,y)[0]
        n=same=0
        for (s0,s1),(q0,q1) in zip(aln.aligned[0],aln.aligned[1]):
            for k in range(s1-s0): n+=1;same+=x[s0+k]==y[q0+k]
        row.append((n,same/n))
    print(g,'JH2 identity %.3f (%d aa)'%(row[0][1],row[0][0]),'JH1/catalytic identity %.3f (%d aa)'%(row[1][1],row[1][0]))

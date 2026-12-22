"""ANARCII (IMGT) numbering of 6WGL Fab variable domains; compare with native dupilumab Fab 6WGB."""
from anarcii import Anarcii
from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import protein_letters_3to1_extended
from Bio.Align import PairwiseAligner
P=MMCIFParser(QUIET=True,auth_residues=False)
def seq_of(pdb,ch):
    s=P.get_structure(pdb,f'/app/data/raw/{pdb}.cif')[0]
    seq=''; labs=[]
    for r in s[ch].get_residues():
        if r.id[0]!=' ' or not r.has_id('CA'): continue
        seq+=protein_letters_3to1_extended.get(r.resname,'X'); labs.append(r.id[1])
    return seq,labs
S={(p,c):seq_of(p,c) for p in ['6WGL','6WGB'] for c in ['A','B']}
print('=== 6WGL (complex) vs 6WGB (native dupilumab Fab) variable/constant sequence identity ===')
al=PairwiseAligner(mode='global',match_score=2,mismatch_score=-1,open_gap_score=-6,extend_gap_score=-0.5,target_end_gap_score=0,query_end_gap_score=0)
for c in ['A','B']:
    a=S[('6WGL',c)][0][:130]; b=S[('6WGB',c)][0][:130]
    aln=al.align(a,b)[0]
    A,B=aln[0],aln[1]
    ident=sum(x==y for x,y in zip(A,B) if x!='-' and y!='-'); n=sum(x!='-' and y!='-' for x,y in zip(A,B))
    print(f'chain {c}: {ident}/{n} aligned residues identical = {ident/n:.4f}; gaps (unresolved in 6WGB or insertions) = {sum(x=="-" or y=="-" for x,y in zip(A,B))}')
m=Anarcii(seq_type='antibody',mode='speed',cpu=True,ncpu=4,verbose=False,low_score_warn=False)
r=m.number({'H':S[('6WGL','A')][0][:130],'L':S[('6WGL','B')][0][:130]})
contacts={'H':[30,33,50,51,52,53,54,57,59,99,100,102,103,104,105,106,107,108],
          'L':[31,32,37,97,98,99,101]}
print('=== Contact residues mapped to IMGT CDRs ===')
for c,cs in contacts.items():
    v=r[c]; labs=S[('6WGL','A' if c=='H' else 'B')][1]
    lab2num={}; k=0
    for (pos,ins),aa in v['numbering']:
        if aa!='-' and k<len(labs):
            lab2num.setdefault(labs[k],[]).append(pos); k+=1
    cdr=lambda p: 27<=p<=38 or 56<=p<=65 or 105<=p<=117
    nums={x:lab2num.get(x,[]) for x in cs}
    print('chain',c,'scheme',v['scheme'],'type',v['chain_type'],'anarcii score',round(v['score'],1))
    print('contact (entity label -> IMGT number):',nums)
    hit=sum(any(cdr(p) for p in nums[x]) for x in cs)
    print('contact residues in IMGT CDR1/2/3:',hit,'/',len(cs))
    for lo,hi,name in [(27,38,'CDR1'),(56,65,'CDR2'),(105,117,'CDR3')]:
        print(' ',name,'entity labels',[l for l,ps in lab2num.items() if any(lo<=p<=hi for p in ps)])

from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import protein_letters_3to1
import sys
def seq(p): return ''.join(open('/app/analysis/data/'+p+'.fasta').read().split('\n')[1:])
uni={'6UMG':{'C':'Q16602','R':'O60894'},'6E3Y':{'R':'Q16602','E':'O60894','P':'P06881'}}
for pdb,chains in uni.items():
    s=MMCIFParser(QUIET=True).get_structure(pdb,'/app/analysis/data/'+pdb+'.cif')[0]
    for ch,acc in chains.items():
        u=seq(acc); res=[r for r in s[ch] if r.id[0]==' ' and r.get_resname() in protein_letters_3to1]
        ok=0; bad=[]
        for r in res:
            n=r.id[1]; aa=protein_letters_3to1[r.get_resname()]
            if 1<=n<=len(u) and u[n-1]==aa: ok+=1
            else: bad.append((n,aa,u[n-1] if n<=len(u) else '?'))
        print(pdb,ch,acc,'nres',len(res),'match',ok,'mismatch',len(bad),'examples',bad[:8])

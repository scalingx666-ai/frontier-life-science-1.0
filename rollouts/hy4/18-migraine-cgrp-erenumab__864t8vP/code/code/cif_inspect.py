from Bio.PDB import MMCIFParser
import sys, collections
p=MMCIFParser(QUIET=True)
for f in sys.argv[1:]:
    s=p.get_structure(f[:4], '/app/analysis/data/'+f)
    print('===',f,'models',len(s))
    for m in s:
        for ch in m:
            res=[r for r in ch if r.id[0]==' ']
            print(' chain',ch.id,'nres',len(res),'first',res[0].id[1],res[0].get_resname(),'last',res[-1].id[1],res[-1].get_resname(), 'natoms',len(list(ch.get_atoms())))
        break

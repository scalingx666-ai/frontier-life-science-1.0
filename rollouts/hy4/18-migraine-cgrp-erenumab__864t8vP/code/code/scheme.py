from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import sys
d=MMCIF2Dict('/app/analysis/data/'+sys.argv[1])
keys=['pdb_strand_id','pdb_seq_num','auth_seq_num','pdb_mon_id','auth_mon_id','hetero']
cols={'pdb_strand_id':d['_pdbx_poly_seq_scheme.pdb_strand_id']}
for k in keys[1:]: cols[k]=d['_pdbx_poly_seq_scheme.'+k]
n=len(cols['pdb_strand_id']); lim=int(sys.argv[3]) if len(sys.argv)>3 else n
c=0
for i in range(n):
    if cols['pdb_strand_id'][i]==sys.argv[2] and c<lim:
        print(' '.join(str(cols[k][i]) for k in keys)); c+=1

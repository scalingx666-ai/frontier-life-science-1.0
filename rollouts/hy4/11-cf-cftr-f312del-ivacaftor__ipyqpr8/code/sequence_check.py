from Bio import SeqIO
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
seq=str(SeqIO.read('/app/data/raw/P13569.fasta','fasta').seq)
print('UniProt P13569 length',len(seq),'residue 312',seq[311],'304-316',seq[303:316])
for pdb in ['6O2P','6O1V','8EIQ']:
 d=MMCIF2Dict(f'/app/data/raw/cif/{pdb}.cif')
 ent=d['_entity_poly.pdbx_seq_one_letter_code_can'][0].replace('\n','')
 print(pdb,'entity length',len(ent),'entity residue 312',ent[311],'304-316',ent[303:316],'first1480 matches UniProt',sum(a==b for a,b in zip(seq,ent[:1480])),'out of 1480')
 print(' struct_ref_seq rows:')
 for i in range(len(d['_struct_ref_seq.align_id'])):
  print(' ',[d[f'_struct_ref_seq.{k}'][i] for k in ['pdbx_strand_id','seq_align_beg','seq_align_end','pdbx_db_accession','db_align_beg','db_align_end','pdbx_auth_seq_align_beg','pdbx_auth_seq_align_end']])
 # coordinate residues 304-316 from atom_site
 keys=[k for k in d if k.startswith('_atom_site.')]
 cols=[k[11:] for k in keys]
 rows=[]
 for vals in zip(*[d[k] for k in keys]):
  r=dict(zip(cols,vals))
  if r['label_asym_id']=='A' and r['label_comp_id'] in {'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'} and r['label_atom_id']=='CA' and 304<=int(r['auth_seq_id'])<=316:
   rows.append((int(r['auth_seq_id']),r['auth_comp_id'],r['label_seq_id']))
 print(' coord CA 304-316',rows)

import json
from Bio import Align
from Bio.Align import substitution_matrices
seqs=json.load(open('/app/analysis/jak_uniprot_sequences.json'))
contacts=json.load(open('/app/analysis/6NZP_contacts.json'))['A']['residues']
tyk_start=575; tyk_end=869
target=seqs['TYK2'][tyk_start-1:tyk_end]
contact=[(r[:-3],int(r[3:]),r[:3]) for r,_,_,_ in contacts]  # placeholder, replaced below
contact=[]
for entry in contacts:
 label=entry[0]; aa3=''.join(c for c in label if c.isalpha()); pos=int(''.join(c for c in label if c.isdigit())); contact.append((aa3,pos))
aligner=Align.PairwiseAligner(mode='local',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
out={}
for gene,seq in seqs.items():
 aln=aligner.align(target,seq)[0]
 blocks=aln.aligned
 mapping={}
 identical=0; total=0
 for (a0,a1),(b0,b1) in zip(*blocks):
  for off in range(a1-a0): mapping[a0+off]=b0+off
  identical+=sum(target[a0+off]==seq[b0+off] for off in range(a1-a0)); total+=a1-a0
 print(gene,'score',aln.score,'aligned',total,'identity',identical/total,'mapping',len(mapping))
 mapping=[]
 for aa3,pos in contact:
  idx=pos-tyk_start
  j=None
  for (a0,a1),(b0,b1) in zip(*blocks):
   if a0<=idx<a1: j=b0+(idx-a0)
  mapping.append({'TYK2_res':aa3+str(pos),'TYK2_aa':target[idx],'other_pos':None if j is None else int(j+1),'other_aa':None if j is None else seq[j]})
 out[gene]={'score':aln.score,'aligned':total,'identity':identical/total,'aligned_blocks':blocks.tolist(),'contacts':mapping}
 print('contact identities',sum(c['TYK2_aa']==c['other_aa'] for c in mapping),'/',len(mapping),[(c['TYK2_res'],c['other_aa'],c['other_pos']) for c in mapping])
json.dump(out,open('/app/analysis/jak_pocket_alignment.json','w'),indent=1,default=lambda o:o.item())

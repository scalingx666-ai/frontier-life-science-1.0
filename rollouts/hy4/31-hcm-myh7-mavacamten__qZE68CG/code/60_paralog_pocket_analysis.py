"""Could the observed XB2 pocket discriminate MYH7 from other human MYH paralogs?"""
from __future__ import annotations
import json
import pandas as pd
from Bio.Align import PairwiseAligner, substitution_matrices
from common import DATA, PROOF, get, write_json

url='https://rest.uniprot.org/uniprotkb/stream'
params={'query':'(gene:MYH*) AND (organism_id:9606) AND (reviewed:true)',
        'fields':'accession,gene_primary,sequence','format':'tsv'}
text=get(url,params,timeout=60).text
(DATA/'human_MYH_sequences.tsv').write_text(text)
df=pd.read_csv(DATA/'human_MYH_sequences.tsv',sep='\t')
def fasta(path):return ''.join(x.strip() for x in (DATA/path).read_text().splitlines() if not x.startswith('>'))
human=fasta('P12883.fasta')
pocket=set(json.loads((PROOF/'structure_chemistry_results.json').read_text())['pocket_overlaps']['consensus_XB2_positions'])
aligner=PairwiseAligner();aligner.mode='global';aligner.substitution_matrix=substitution_matrices.load('BLOSUM62')
aligner.open_gap_score=-10;aligner.extend_gap_score=-0.5
out={}
for _,row in df.iterrows():
    gene=str(row['Gene Names (primary)'])
    if not gene.startswith('MYH') or gene in ('MUTYH',):continue
    seq=str(row['Sequence'])
    if len(seq)<1000:continue
    alignment=aligner.align(human,seq)[0]
    blocks=list(zip(alignment.aligned[0],alignment.aligned[1]))
    mapping={h0+k+1:seq[b0+k] for (h0,h1),(b0,b1) in blocks for k in range(h1-h0)}
    overall=sum(human[h0+k]==seq[b0+k] for (h0,h1),(b0,b1) in blocks for k in range(h1-h0))/sum(h1-h0 for (h0,h1),(b0,b1) in blocks)
    aligned_pocket={p:mapping.get(p) for p in sorted(pocket)}
    identical=sum(human[p-1]==aa for p,aa in aligned_pocket.items() if aa is not None)
    out[gene]={'accession':row['Entry'],'length':len(seq),'overall_identity_to_MYH7':overall,
      'pocket_aligned':sum(aa is not None for aa in aligned_pocket.values()),
      'pocket_identical':identical,'pocket_residues':aligned_pocket}
write_json('paralog_pocket_results.json',out)
for gene,v in sorted(out.items(),key=lambda z:-z[1]['pocket_identical']):
    print(gene,v['accession'],'identity',round(v['overall_identity_to_MYH7'],4),'pocket_identical',v['pocket_identical'],'/',v['pocket_aligned'])

#!/usr/bin/env python3
"""Compare the Cav1.2 dihydropyridine-pocket residues with other human Cav alpha1 sequences."""
import requests,json,io
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from structure_alignment import align

genes=['CACNA1C','CACNA1D','CACNA1S','CACNA1F','CACNA1A','CACNA1B','CACNA1E','CACNA1G','CACNA1H','CACNA1I']
acc={}
for g in genes:
 r=requests.get('https://rest.uniprot.org/uniprotkb/search',params={'query':f'gene_exact:{g} AND organism_id:9606 AND reviewed:true','format':'tsv','fields':'accession,id,gene_primary,length','size':5},timeout=30)
 rows=[x.split('\t') for x in r.text.strip().split('\n')[1:]]
 acc[g]=rows[0][0] if rows else None
print('UniProt accessions',acc)
seq={}
for g,a in acc.items():
 if not a: continue
 s=str(SeqIO.read(io.StringIO(requests.get(f'https://rest.uniprot.org/uniprotkb/{a}.fasta',timeout=30).text),'fasta').seq)
 seq[g]=s
 open(f'/app/analysis/uniprot_{g}_{a}.fasta','w').write(f'>{g}|{a}\n{s}\n')
ref=json.load(open('/app/analysis/structure_alignment.json'))
positions=[x['cav12_auth'] for x in ref['pocket_pair_details']]
refaa=[x['cav12_aa'] for x in ref['pocket_pair_details']]
out={'accessions':acc,'cav12_pocket_positions_canonical_Q13936':positions,'cav12_pocket_aa':refaa,'comparisons':{}}
for g,s in seq.items():
 if g=='CACNA1C': continue
 aln,map12,ident,naligned=align(seq['CACNA1C'],s)
 # map cav12 positions to target aligned positions
 mapped={p: map12.get(p) for p in positions}
 taa=[s[p-1] if p else '-' for p in mapped.values()]
 matches=sum(a==b for a,b in zip(refaa,taa))
 out['comparisons'][g]={'length':len(s),'global_identity_fraction':float(ident/naligned),
    'mapped_pocket_positions':{int(k):(int(v) if v else None) for k,v in mapped.items()},'target_pocket_aa':''.join(taa),
    'identical_pocket_residues':int(matches),'pocket_identity_fraction':float(matches/len(refaa))}
 print(g,len(s),'global',round(ident/naligned,3),'pocket',matches,'/',len(refaa),''.join(taa))
json.dump(out,open('/app/analysis/pocket_conservation.json','w'),indent=2)

from Bio import Align, SeqIO
from Bio.SeqUtils import seq1
import re

human = str(SeqIO.read('structures/Q99814.fasta', 'fasta').seq)
mouse = str(SeqIO.read('structures/P97481.fasta', 'fasta').seq)
construct_7w80 = 'MADKEKKRSSSELRKEKSRDAARCRRSKETEVFYELAHELPLPHSVSSHLDKASIMRLAISFLRTHKLLSSVCSENESEAEADQQMDNLYLKALEGFIAVVTQDGDMIFLSENISKFMGLTQVELTGHSIFDFTHPCDHEEIRENLTLKNGSGFGKKSKDVSTERDFFMRMKCTVTNRGRTVNLKSATWKVLHCTGQVRVYNNCPPHSSLCGSKEPLLSCLIIMCEPIQHPSHMDIPLDSKTFLSRHSMDMKFTYCDDRILELIGYHPEELLGRSAYEFYHALDSENMTKSHQNLCTKGQVVSGQYRMLAKHGGYVWLETQGTVIYNPRNLQPQCIMCVNYVLSEIEKNDVVFSMDQTES'
construct_5ufp = 'GEFLGLDSKTFLSEHSMDMKFTYCDDRITELIGYHPEELLGRSAYEFYHALDSENMTKSHQNLCTKGQVVSGQYRMLAKHGGYVWLETQGTVIYNPRNLQPQCIMCVNYVLSEIE'
aligner = Align.PairwiseAligner()
aligner.mode = 'local'
aligner.match_score = 2
aligner.mismatch_score = -1
aligner.open_gap_score = -5
aligner.extend_gap_score = -0.5

print('=== C4.1 UniProt sequence records ===')
print('Q99814 EPAS1_HUMAN length', len(human))
print('P97481 EPAS1_MOUSE length', len(mouse))
print('construct 7W80 entity 2 length', len(construct_7w80))
print('construct 5UFP entity 1 length', len(construct_5ufp))
for reference_name, reference, query_name, query in [
    ('mouse P97481', mouse, '7W80 entity 2', construct_7w80),
    ('human Q99814', human, '7W80 entity 2', construct_7w80),
    ('human Q99814', human, '5UFP entity 1', construct_5ufp),
]:
    alignment = aligner.align(reference, query)[0]
    blocks = alignment.aligned
    identical = mismatches = 0
    differences = []
    for (reference_start, reference_end), (query_start, query_end) in zip(*blocks):
        reference_piece = reference[reference_start:reference_end]
        query_piece = query[query_start:query_end]
        identical += sum(left == right for left, right in zip(reference_piece, query_piece))
        for index, (left, right) in enumerate(zip(reference_piece, query_piece)):
            if left != right:
                mismatches += 1
                differences.append((reference_start + index + 1, left, right))
    print(query_name, 'aligned to', reference_name, 'identity', f'{identical}/{identical+mismatches}',
          'fraction', round(identical / (identical + mismatches), 6),
          'reference range', blocks[0][0][0] + 1, blocks[0][-1][1],
          'differences', differences)

print('\n=== C4.2 human/mouse PAS-B and pocket conservation ===')
pocket_first_shell = [244, 246, 248, 252, 254, 277, 280, 281, 289, 292, 293, 296, 302, 304, 307, 309, 319, 321, 323, 337, 339, 341]
for span_start, span_end, label in [(3, 361, '7W80 construct range'), (239, 350, 'PAS-B domain range'), (239, 348, 'human crystallized range')]:
    differences = [(position, human[position - 1], mouse[position - 1]) for position in range(span_start, span_end + 1) if human[position - 1] != mouse[position - 1]]
    identity = (span_end - span_start + 1 - len(differences)) / (span_end - span_start + 1)
    print(label, f'{span_start}-{span_end}', 'sites', span_end - span_start + 1,
          'identity', round(identity, 6), 'differences', differences)
print('first-shell pocket residues', len(pocket_first_shell), 'human/mouse identical',
      all(human[position - 1] == mouse[position - 1] for position in pocket_first_shell),
      'differences', [(position, human[position - 1], mouse[position - 1]) for position in pocket_first_shell if human[position - 1] != mouse[position - 1]])
print('human residue 323', human[322], 'mouse residue 323', mouse[322])
print('human residue 247', human[246], 'mouse residue 247', mouse[246])

print('\n=== C4.3 DBREF/SEQADV construct declarations in coordinate files ===')
for accession in ['7W80', '5UFP', '8CK3', '6D0C']:
    for line in open(f'structures/{accession}.pdb'):
        if re.match(r'^(DBREF|SEQADV)', line):
            print(accession, line.rstrip())

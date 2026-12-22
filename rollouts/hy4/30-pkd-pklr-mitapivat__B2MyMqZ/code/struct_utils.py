"""Helpers: mmCIF parsing and mapping of deposited residue numbers to UniProt P30613."""
import json, gemmi
from Bio import Align
from Bio.Align import substitution_matrices

REF = json.load(open('/app/data/P30613.json'))['sequence']['value']

def cif_doc(path): return gemmi.cif.read_file(path).sole_block()

def entity_sequences(doc):
    """Return {entity_id: one-letter canonical polymer sequence}."""
    tab = doc.find('_entity_poly.', ['entity_id', 'pdbx_seq_one_letter_code_can'])
    return {row[0]: str(row[1]).replace('\n','').strip(';') for row in tab}

def align_to_ref(seq):
    aligner = Align.PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.load('BLOSUM62')
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    aln = aligner.align(REF, seq)[0]
    # alignment blocks map reference index -> sequence index
    map_s2r, identities = {}, 0
    for (r0,r1),(s0,s1) in zip(*aln.aligned):
        for offset in range(r1-r0):
            r, s = r0+offset, s0+offset
            map_s2r[s+1] = r+1  # 1-based
            identities += int(REF[r]==seq[s])
    return map_s2r, identities, aln.score

def atom_label_map(doc):
    """(auth_asym_id, auth_seq_id) -> (label_asym_id, label_seq_id, label_entity_id, label_comp_id)."""
    tab = doc.find('_atom_site.', ['label_asym_id','label_entity_id','label_seq_id','label_comp_id',
                                  'auth_asym_id','auth_seq_id','auth_comp_id'])
    out={}
    for row in tab:
        if row[2] != '.' and row[2] != '?':
            out[(str(row[4]),str(row[5]))] = (str(row[0]),int(row[2]),str(row[1]),str(row[3]))
    return out

def structure_context(path):
    doc = cif_doc(path)
    ents = entity_sequences(doc)
    lab = atom_label_map(doc)
    maps = {eid: align_to_ref(seq) for eid,seq in ents.items()}
    st = gemmi.read_structure(path)
    def refnum(chain_name, auth_seq):
        key=(str(chain_name),str(auth_seq))
        if key not in lab: return None
        _, seqidx, eid, _ = lab[key]
        return maps[eid][0].get(seqidx)
    return {'doc':doc,'entities':ents,'maps':maps,'label':lab,'structure':st,'refnum':refnum}

if __name__=='__main__':
    for p in ['8XFD','9WDO','9WDQ','14CK','2VGB','6NN4','9RDF','9W4Q']:
        c=structure_context(f'/app/data/cif/{p}.cif')
        print('==',p)
        for eid,seq in c['entities'].items():
            m,ids,score=c['maps'][eid]
            print(' entity',eid,'len',len(seq),'aligned-ref-pos',len(m),'identical',ids,'score',score,'start',seq[:12])
        st=c['structure']; ch=st[0][0]
        poly=[r for r in ch if r.entity_type==gemmi.EntityType.Polymer]
        print(' first chain',ch.name,'n polymer residues',len(poly),'first',[(r.name,r.seqid.num,c['refnum'](ch.name,r.seqid.num)) for r in poly[:4]],'last',[(r.name,r.seqid.num,c['refnum'](ch.name,r.seqid.num)) for r in poly[-4:]])

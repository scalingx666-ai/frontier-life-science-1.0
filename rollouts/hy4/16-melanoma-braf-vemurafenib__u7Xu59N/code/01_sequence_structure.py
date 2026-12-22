"""Sequence and structure of BRAF V600E and vemurafenib binding.

Raw inputs: UniProt P15056 (JSON+FASTA), PubChem CID 42611257 property record,
RCSB chemical component dictionaries and PDB coordinate files.
"""
import json, itertools, math
import numpy as np
from Bio.PDB import PDBParser, MMCIFParser
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem import Descriptors

D = '/app/data/'
OUT = '/app/analysis/tables/'

def load_json(p):
    return json.load(open(D + p))

# ---------- sequence / domain annotation (UniProt) ----------
up = load_json('P15056.json')
seq = ''.join(open(D + 'P15056.fasta').read().splitlines()[1:])
print('UniProt', up['primaryAccession'], 'length', len(seq), 'seq length in json', up['sequence']['length'])
print('residue 600 =', seq[599], 'context 590-610 =', seq[589:610])
feats = []
for f in up.get('features', []):
    loc = f['location']
    s, e = loc['start']['value'], loc['end']['value']
    if f['type'] in ('Domain', 'Active site', 'Binding site', 'Region', 'Motif') and (s <= 600 <= e or f['type'] == 'Domain'):
        feats.append((f['type'], s, e, f.get('description', '')))
for f in feats: print('FEATURE', *f)
# catalytic / activation segment motifs
for motif, start in [('DFG', 594), ('GxGxxG', 462), ('HRD', 574), ('APE', 621)]:
    print('MOTIF', motif, start, seq[start-1:start+len(motif)-1])

# ---------- chemical identity: PubChem CID vs PDB ligand 032 ----------
pub = load_json('pubchem_assaysummary.json')  # not used for conclusions
ccd032 = load_json('chemcomp_032.json')
pubchem_props = {"CID": 42611257, "InChIKey": "GPXBXXGIAQBQNI-UHFFFAOYSA-N",
    "ConnectivitySMILES": "CCCS(=O)(=O)NC1=C(C(=C(C=C1)F)C(=O)C2=CNC3=C2C=C(C=N3)C4=CC=C(C=C4)Cl)F",
    "MolecularFormula": "C23H18ClF2N3O3S"}  # from executed PubChem PUG-REST property call
d032 = ccd032['rcsb_chem_comp_descriptor']
print('IDENTITY PubChem InChIKey', pubchem_props['InChIKey'], 'CCD032 InChIKey', d032['InChIKey'],
      'MATCH', pubchem_props['InChIKey'] == d032['InChIKey'])
m1 = Chem.MolFromSmiles(pubchem_props['ConnectivitySMILES']); m2 = Chem.MolFromSmiles(d032['SMILES'])
print('IDENTITY formula PubChem', pubchem_props['MolecularFormula'], 'CCD', ccd032['chem_comp']['formula'])
print('IDENTITY RDKit canonical SMILES match', Chem.MolToSmiles(m1) == Chem.MolToSmiles(m2))
print('IDENTITY molecular weight RDKit', round(Descriptors.ExactMolWt(m1), 3))

# ---------- compare PLX4720 (3C4C, WT at codon 600) to vemurafenib ----------
import urllib.request
def rcsb_ccd(comp):
    p = D + f'chemcomp_{comp}.json'
    try: return load_json(f'chemcomp_{comp}.json')
    except FileNotFoundError:
        urllib.request.urlretrieve('https://data.rcsb.org/rest/v1/core/chemcomp/' + comp, p)
        return load_json(f'chemcomp_{comp}.json')
ccd324 = rcsb_ccd('324')
m324 = Chem.MolFromSmiles(ccd324['rcsb_chem_comp_descriptor']['SMILES'])
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
sim = DataStructs.TanimotoSimilarity(gen.GetFingerprint(m1), gen.GetFingerprint(m324))
print('LIGAND 324 (3C4C, PLX4720) formula', ccd324['chem_comp']['formula'], 'Tanimoto(vem, PLX4720) =', round(sim, 4))
print('LIGAND 324 name', ccd324['chem_comp']['name'])

# ---------- geometry of ligand binding sites ----------
parser = PDBParser(QUIET=True)
AA = set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split())

def structure(pdbid):
    return parser.get_structure(pdbid, D + pdbid + '.pdb')

def ligand_residues(st, comp):
    out = []
    for model in st:
        for chain in model:
            for res in chain:
                if res.resname == comp and res.id[0].startswith('H_'):
                    out.append((chain.id, res))
    return out

def protein_atoms(st, chain_id):
    return [(res, a) for res in st[0][chain_id] if res.resname in AA for a in res if a.element != 'H']

def contacts(st, chain_id, lig):
    ligatoms = [a for a in lig if a.element != 'H']
    patoms = protein_atoms(st, chain_id)
    d = np.array([[np.linalg.norm(a.coord - b.coord) for _, b in patoms] for a in ligatoms])
    close = d <= 4.0
    per_res = {}
    for i, a in enumerate(ligatoms):
        for j in np.where(close[i])[0]:
            res, b = patoms[j]
            key = (res.resname, res.id[1])
            per_res.setdefault(key, []).append((a.get_name(), b.get_name(), round(float(d[i, j]), 2)))
    hbonds = []
    donors_accept = {'N', 'O', 'S'}
    for i, a in enumerate(ligatoms):
        if a.element not in donors_accept: continue
        for j in np.where(d[i] <= 3.5)[0]:
            res, b = patoms[j]
            if b.element in donors_accept:
                hbonds.append((a.get_name(), f'{res.resname}{res.id[1]}', b.get_name(), round(float(d[i, j]), 2)))
    return {'n_lig_atoms': len(ligatoms), 'n_protein_atoms_4A': int((d <= 4.0).any(axis=0).sum()),
            'n_protein_atoms_4_5A': int((d <= 4.5).any(axis=0).sum()),
            'residues_4A': sorted(per_res), 'n_residues_4A': len(per_res),
            'min_distance': round(float(d.min()), 2), 'hbond_candidates': hbonds,
            'centroid': np.mean([a.coord for a in ligatoms], axis=0)}

def near_residue(st, chain_id, lig, resnum, cutoff=99.0):
    ats = [a for a in lig if a.element != 'H']
    for res in st[0][chain_id]:
        if res.id[1] == resnum and res.resname in AA:
            pa = [a for a in res if a.element != 'H']
            dd = np.array([[np.linalg.norm(a.coord - b.coord) for b in pa] for a in ats])
            return round(float(dd.min()), 2)
    return None

results = {}
for pdbid, comp, chain in [('3OG7', '032', 'A'), ('4RZV', '032', 'A'), ('5HES', '032', 'A'), ('3C4C', '324', 'A')]:
    st = structure(pdbid)
    lig = [r for c, r in ligand_residues(st, comp) if c == chain][0]
    info = contacts(st, chain, lig)
    info['distance_to_residue_600'] = near_residue(st, chain, lig, 600)
    info['chain'] = chain
    results[pdbid] = info
    print('\nGEOMETRY', pdbid, comp, 'chain', chain)
    print(' ligand atoms', info['n_lig_atoms'], 'protein atoms within 4A', info['n_protein_atoms_4A'],
          'within 4.5A', info['n_protein_atoms_4_5A'], 'contact residues', info['n_residues_4A'],
          'min distance', info['min_distance'], 'distance to residue 600', info['distance_to_residue_600'])
    print(' residues', ' '.join(f'{r}{n}' for r, n in info['residues_4A']))
    print(' H-bond candidates', info['hbond_candidates'][:20])

# overlap of BRAF contact residues between V600E-vemurafenib and WT-PLX4720
a = {(n) for r, n in results['3OG7']['residues_4A']}
b = {(n) for r, n in results['3C4C']['residues_4A']}
print('\nCONTACT OVERLAP 3OG7 vs 3C4C: intersection', len(a & b), 'union', len(a | b),
      'Jaccard', round(len(a & b) / len(a | b), 3))
print('3OG7 only', sorted(a - b), '3C4C only', sorted(b - a))

# superposition of kinase domains (shared CA atoms of chain A) and ligand centroid separation
def ca(st, chain):
    return {res.id[1]: np.array(res['CA'].coord) for res in st[0][chain]
            if res.resname in AA and 'CA' in res}
s1, s2 = structure('3OG7'), structure('3C4C')
c1, c2 = ca(s1, 'A'), ca(s2, 'A')
keys = sorted(set(c1) & set(c2))
X, Y = np.array([c1[k] for k in keys]), np.array([c2[k] for k in keys])
Xc, Yc = X - X.mean(0), Y - Y.mean(0)
U, S, Vt = np.linalg.svd(Xc.T @ Yc)
R = U @ Vt
if np.linalg.det(R) < 0:
    U[:, -1] *= -1; R = U @ Vt
rms = np.sqrt(((Xc @ R - Yc) ** 2).sum(axis=1).mean())
cen2 = results['3C4C']['centroid'] @ R + (X.mean(0) - Y.mean(0) @ R)
cen1 = results['3OG7']['centroid']
print('SUPERPOSITION shared CA', len(keys), 'RMSD', round(float(rms), 2), 'A',
      'ligand centroid separation after superposition', round(float(np.linalg.norm(cen1 - cen2)), 2), 'A')
out = {'uniprot': up['primaryAccession'], 'seq_len': len(seq), 'res600': seq[599],
       'kinase_features': feats, 'pubchem': pubchem_props, 'ccd032_inchikey': d032['InChIKey'],
       'plx4720_tanimoto': sim, 'geometry': {k: {kk: (vv.tolist() if isinstance(vv, np.ndarray) else
            [[r, n] for r, n in vv] if kk == 'residues_4A' else vv) for kk, vv in v.items()} for k, v in results.items()},
       'contact_jaccard': len(a & b) / len(a | b), 'superposition': {'n_ca': len(keys), 'rmsd': float(rms),
            'centroid_separation': float(np.linalg.norm(cen1 - cen2))}}
json.dump(out, open(OUT + 'structure_results.json', 'w'), indent=1)

import json,io,numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors,Crippen,rdFingerprintGenerator,DataStructs
files={'crizotinib':'structure/crizotinib_3d.sdf','CB-839 (63J)':'structure/63J_ideal.sdf','BPTES (04A)':'structure/04A_ideal.sdf','B4A':'structure/B4A_ideal.sdf','UPGL00012 (Q9A)':'structure/Q9A_ideal.sdf','L-glutamine (GLN)':'structure/GLN_ideal.sdf'}
mols={k:Chem.RemoveHs(next(iter(Chem.SDMolSupplier(v,removeHs=False)))) for k,v in files.items()}
gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
fps={k:gen.GetFingerprint(m) for k,m in mols.items()}
print('=== 2D Morgan (ECFP4) Tanimoto to crizotinib, and physicochemical descriptors')
print(f"{'name':22s} {'MW':>7s} {'cLogP':>6s} {'TPSA':>6s} {'HBD':>3s} {'HBA':>3s} {'RotB':>4s} {'Heavy':>5s} {'Tanimoto':>9s}")
rows=[]
for k,m in mols.items():
    d={'name':k,'MW':Descriptors.MolWt(m),'cLogP':Crippen.MolLogP(m),'TPSA':Descriptors.TPSA(m),
       'HBD':Descriptors.NumHDonors(m),'HBA':Descriptors.NumHAcceptors(m),'RotB':Descriptors.NumRotatableBonds(m),
       'Heavy':m.GetNumHeavyAtoms(),'Tanimoto':DataStructs.TanimotoSimilarity(fps['crizotinib'],fps[k])}
    rows.append(d); print(f"{k:22s} {d['MW']:7.1f} {d['cLogP']:6.2f} {d['TPSA']:6.1f} {d['HBD']:3d} {d['HBA']:3d} {d['RotB']:4d} {d['Heavy']:5d} {d['Tanimoto']:9.3f}")
json.dump(rows,open('tables/chem_compare.json','w'),indent=1)
# sequence comparison GLS catalytic region vs ALK kinase domain
from Bio import SeqIO,Align
import urllib.request
gls=''.join(str(SeqIO.read(io.StringIO(urllib.request.urlopen('https://rest.uniprot.org/uniprotkb/O94925.fasta').read().decode()),'fasta').seq).split())
alk=''.join(str(SeqIO.read(io.StringIO(urllib.request.urlopen('https://rest.uniprot.org/uniprotkb/Q9UM73.fasta').read().decode()),'fasta').seq).split())
alk=''.join(x for x in alk if not x.startswith('>'))
q=json.load(urllib.request.urlopen('https://rest.uniprot.org/uniprotkb/Q9UM73.json'))
dom=[f for f in q['features'] if f['type']=='Domain' and 'kinase' in f.get('description','').lower()]
print('ALK kinase domains',[(f['location']['start']['value'],f['location']['end']['value'],f['description']) for f in dom])
if dom: alk=alk[dom[0]['location']['start']['value']-1:dom[0]['location']['end']['value']]
print('GLS length',len(gls),'ALK kinase domain length',len(alk))
aligner=Align.PairwiseAligner(); aligner.mode='global'; aligner.match_score=1; aligner.mismatch_score=-1; aligner.open_gap_score=-2; aligner.extend_gap_score=-0.5
a=aligner.align(gls,alk)[0]
s=str(a).splitlines(); matches=sum(1 for x in s[1] if x=='|'); alnlen=len(s[1].replace(' ',''))
print('global alignment length',alnlen,'identical matches',matches,'identity fraction',matches/max(len(gls),len(alk)))
# UniProt GLS domain features
d=json.load(open('O94925.json'))
for f in d['features']:
    if f['type'] in ('Domain','Region','Active site','Binding site'):
        print('feature',f['type'],f['location']['start']['value'],f['location']['end']['value'],f.get('description',''))

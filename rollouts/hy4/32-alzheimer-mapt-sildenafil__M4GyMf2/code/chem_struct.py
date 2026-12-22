import requests, json, collections, numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator, Descriptors
# PubChem SDF for sildenafil CID 5212
sdf=requests.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/5212/SDF?record_type=2d',timeout=60).text
open('/app/data/sildenafil_CID5212.sdf','w').write(sdf)
m=Chem.MolFromMolBlock(sdf)
print('SDF bytes',len(sdf),'atoms',m.GetNumAtoms(),'MW',round(Descriptors.MolWt(m),2),'logP',round(Descriptors.MolLogP(m),2),'HBD',Descriptors.NumHDonors(m),'HBA',Descriptors.NumHAcceptors(m),'TPSA',round(Descriptors.TPSA(m),1))
gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
fp=gen.GetFingerprint(m)
# RCSB chemical component VIA
via=requests.get('https://data.rcsb.org/rest/v1/core/chemcomp/VIA',timeout=60).json()
print('VIA name',(via.get('chem_comp') or {}).get('name'),'formula',(via.get('chem_comp') or {}).get('formula'))
desc=via.get('pdbx_chem_comp_descriptor') or via.get('rcsb_chem_comp_descriptor') or []
print('VIA descriptors',[d for d in desc][:4])
smi=None
for d in desc:
    if d.get('type','').upper() in ('SMILES_CANONICAL','SMILES','SMILES_STEREO','SMILES_CANONICAL_OPENEYE') and d.get('descriptor'): smi=d['descriptor']; break
if smi:
    vm=Chem.MolFromSmiles(smi)
    print('VIA smiles',smi,'tanimoto to PubChem sildenafil',round(DataStructs.TanimotoSimilarity(fp,gen.GetFingerprint(vm)),4))
# ligand comps in tau structures
P=json.load(open('/app/data/meta/pdb_nonpolymer.json'))
E=json.load(open('/app/data/meta/pdb_entries.json'))
T=set(json.load(open('/app/data/meta/pdb_search.json'))['tau_desc'])
common={'MG','ZN','PO4','ADP','AGS','BEF','CL','NA','EDO','SO4','GTP','GDP','CA','PEG','ALF','DMS','DTQ','PGE','GLY','NH2','HG','ATP','ACT','GSH','GOL','ACN','FMT','MES','TRS','EPE','1PE','2PE','NO3','CO3','BR','IOD','MN','FE','K','NA','SO4','CIT','IMD','BME','MPD','IPA','BU3','P6G','PG4','1PG','PGE','DIO','SIN','FLC','TLA','MRD','BOG','LDA','C8E','SAC','URE','UREA','NHE','BTB','TAM','ACE','NH4','AZI','CAC','MLA','OXL','SOG','SOR','TRE','SUC','MAL','GLC','FRU','NAG','MAN','BMA','FUC','EPE'}
c=collections.Counter()
for k,d in P.items():
    pdb=k.split('_')[0]
    if pdb not in T: continue
    cid=(d.get('pdbx_entity_nonpoly') or {}).get('comp_id')
    c[cid]+=1
druglike=[x for x in c.items() if x[0] not in common and x[0] and len(x[0])<=6]
print('tau nonpolymer comps total',sum(c.values()),'unique',len(c),'nontrivial',len(druglike),druglike[:60])
print('VIA in tau structures',c.get('VIA',0))
# similarities of tau ligands to sildenafil
records=[]
for cid,_ in druglike:
    try:
        d=requests.get(f'https://data.rcsb.org/rest/v1/core/chemcomp/{cid}',timeout=30).json()
        ds=d.get('pdbx_chem_comp_descriptor') or d.get('rcsb_chem_comp_descriptor') or []
        smiles=next((x['descriptor'] for x in ds if x.get('type','').upper().startswith('SMILES') and x.get('descriptor')),None)
        if not smiles: continue
        mm=Chem.MolFromSmiles(smiles)
        if mm is None: continue
        records.append((cid,round(DataStructs.TanimotoSimilarity(fp,gen.GetFingerprint(mm)),3),(d.get('chem_comp') or {}).get('name','')))
    except Exception as e: pass
records.sort(key=lambda x:-x[1])
print('tau ligand similarity to sildenafil: n',len(records),'max',records[:12])
json.dump(records,open('/app/analysis/tables/tau_ligand_similarity.json','w'))

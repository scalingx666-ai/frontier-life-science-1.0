from rdkit import Chem
from rdkit.Chem import AllChem,Descriptors
from meeko import MoleculePreparation
import numpy as np,os,json

def pdbqt(mol,name,coords=None):
    m=Chem.Mol(mol)
    if coords is not None:
        conf=m.GetConformer()
        for i,xyz in enumerate(coords): conf.SetAtomPosition(i,xyz)
    m=Chem.AddHs(m,addCoords=True)
    prep=MoleculePreparation(charge_model='gasteiger')
    setups=prep.prepare(m)
    s=prep.write_pdbqt_string()
    open(name+'.pdbqt','w').write(s)
    print(name,'heavy',m.GetNumHeavyAtoms(),'rot',Descriptors.NumRotatableBonds(Chem.RemoveHs(m)),'MW',round(Descriptors.MolWt(Chem.RemoveHs(m)),1),'pdbqt atoms',sum(1 for l in s.splitlines() if l.startswith(('ATOM','HETATM'))))
    return m

# PubChem / RCSB ideal ligands, generate one 3D conformer with ETKDG for reliable geometry
for f in ['crizotinib_3d.sdf','63J_ideal.sdf','04A_ideal.sdf','B4A_ideal.sdf','Q9A_ideal.sdf','GLN_ideal.sdf']:
    mol=next(iter(Chem.SDMolSupplier(f,removeHs=True)))
    mol=Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol,randomSeed=42)
    AllChem.MMFFOptimizeMolecule(mol)
    name=f.split('_')[0]+'_conf'
    pdbqt(Chem.RemoveHs(mol),name)

# crystallographic pose of CB-839 (63J) from 5HL1 chain A, ideal bond orders from RCSB CCD
ideal=next(iter(Chem.SDMolSupplier('63J_ideal.sdf',removeHs=False)))
rows=[l.split() for l in open('63J.cif') if l.startswith('63J  ') and len(l.split())>=18]
heavy_idx=[i for i,a in enumerate(ideal.GetAtoms()) if a.GetSymbol()!='H']
names=[r[1] for r in rows if r[3] not in ('H','D')]
pdb={l[12:16].strip():np.array([float(l[30+8*k:38+8*k]) for k in range(3)]) for l in open('5HL1.pdb') if l.startswith('HETATM') and l[17:20].strip()=='63J' and l[21]=='A'}
assert names==[a.GetProp('_TriposAtomName') if a.HasProp('_TriposAtomName') else '' for a in []] or len(names)==len(heavy_idx)
# assume CCD heavy atom order matches ideal SDF atom order (verified below by element types)
assert [a.GetSymbol() for a in ideal.GetAtoms() if a.GetSymbol()!='H']==[r[3] for r in rows if r[3] not in ('H','D')]
heavyonly=Chem.RemoveHs(ideal)
conf=heavyonly.GetConformer()
for i,n in enumerate(names): conf.SetAtomPosition(i,pdb[n])
pdbqt(heavyonly,'63J_crystalpose')
np.save('63J_crystal_coords.npy',np.array([pdb[n] for n in names]))
json.dump(names,open('63J_crystal_atomnames.json','w'))

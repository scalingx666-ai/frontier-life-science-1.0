"""Direct structural evidence: 8ZML TNIK kinase domain + rentosertib."""
import numpy as np, pandas as pd, gzip, urllib.request, os, json
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial import cKDTree
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

D='/app/data'; T='/app/analysis/tables'; os.makedirs(T,exist_ok=True)
d=MMCIF2Dict(f'{D}/8ZML.cif')
A=pd.DataFrame({k.replace('_atom_site.',''):v for k,v in d.items() if k.startswith('_atom_site.')})
for c in ['Cartn_x','Cartn_y','Cartn_z','occupancy','B_iso_or_equiv','auth_seq_id']: A[c]=pd.to_numeric(A[c],errors='coerce')
A['heavy']=A.type_symbol!='H'
prot=A[(A.group_PDB=='ATOM')&A.heavy].copy()
lig=A[(A.label_comp_id=='A1D8H')&A.heavy].copy()
print(f'atoms: protein={len(prot)}, rentosertib={len(lig)}, chains={lig.auth_asym_id.unique()}')
print('ligand occupancy',lig.occupancy.unique(),'mean B',lig.B_iso_or_equiv.mean(),'protein mean B',prot.B_iso_or_equiv.mean())

def contacts(p,l,cut=4.0):
    tree=cKDTree(p[['Cartn_x','Cartn_y','Cartn_z']].values)
    pairs=tree.query_ball_point(l[['Cartn_x','Cartn_y','Cartn_z']].values,cut)
    out={}
    for li,inds in enumerate(pairs):
        for j in inds:
            q=p.iloc[j]; la=l.iloc[li]
            dist=np.linalg.norm(q[['Cartn_x','Cartn_y','Cartn_z']].values.astype(float)-la[['Cartn_x','Cartn_y','Cartn_z']].values.astype(float))
            key=(q.auth_asym_id,int(q.auth_seq_id),q.auth_comp_id)
            out.setdefault(key,[]).append((round(dist,2),q.label_atom_id,la.label_atom_id,q.type_symbol,la.type_symbol))
    return out
for ch in ['A','B']:
    p=prot[prot.auth_asym_id==ch]; l=lig[lig.auth_asym_id==ch]
    c=contacts(p,l)
    print(f'\n=== chain {ch}: {len(c)} contacting residues within 4 A')
    for k,v in sorted(c.items(),key=lambda x:int(x[0][1])):
        mins=min(v,key=lambda z:z[0])
        print(f'  {k[2]}{k[1]:3d} chain {k[0]}: {len(v):2d} atom pairs, min {mins[0]:.2f} A ({mins[1]}--{mins[2]})')
    hb=[(k,v) for k,v in c.items() if any(x[0]<3.5 and 'N' in (x[3],x[4]) or x[0]<3.5 and 'O' in (x[3],x[4]) for x in v)]
    polar=[(k,x) for k,v in c.items() for x in v if x[0]<3.6 and set((x[3],x[4]))&{'N','O'}]
    print(f'  polar (N/O) contacts <3.6 A: {len(polar)}')
    for k,x in sorted(polar,key=lambda z:z[1][0]): print(f'    {k[2]}{k[1]} {x[1]}--lig {x[2]} {x[0]:.2f} A')
    pd.DataFrame([{'chain':k[0],'resnum':k[1],'resname':k[2],'n_pairs':len(v),'min_dist':min(v)[0]} for k,v in c.items()]).sort_values('resnum').to_csv(f'{T}/8ZML_contacts_{ch}.csv',index=False)

# identity: PubChem SDF vs PDB CCD
m=Chem.SDMolSupplier(f'{D}/rentosertib_2d.sdf',removeHs=False)[0]
smi=Chem.MolToSmiles(Chem.RemoveHs(m)); inchi=Chem.MolToInchiKey(Chem.RemoveHs(m))
print('\n=== identity check')
print('PubChem CID 164938183:',smi,'InChIKey',inchi,'formula',rdMolDescriptors.CalcMolFormula(m),'MW',round(Descriptors.MolWt(m),3))
ccd=MMCIF2Dict(f'{D}/A1D8H.cif')
for k in ['_pdbx_chem_comp_descriptor.descriptor','_pdbx_chem_comp_descriptor.type','_chem_comp.formula','_chem_comp.name','_chem_comp.pdbx_synonyms']:
    if k in ccd: print('CCD',k,ccd[k][:6])
# build mol from CCD atom/bond block
atoms=pd.DataFrame({k.replace('_chem_comp_atom.',''):v for k,v in ccd.items() if k.startswith('_chem_comp_atom.')})
bonds=pd.DataFrame({k.replace('_chem_comp_bond.',''):v for k,v in ccd.items() if k.startswith('_chem_comp_bond.')})
print('CCD atoms',len(atoms),'bonds',len(bonds))
rw=Chem.RWMol(); idx={}
for _,r in atoms.iterrows():
    if r.type_symbol=='H': continue
    a=Chem.Atom(str(r.type_symbol)); a.SetFormalCharge(int(float(r.get('charge',0))) if 'charge' in atoms else 0)
    idx[r.atom_id]=rw.AddAtom(a)
for _,r in bonds.iterrows():
    if r.atom_id_1 in idx and r.atom_id_2 in idx:
        bt={'SING':Chem.BondType.SINGLE,'DOUB':Chem.BondType.DOUBLE,'TRIP':Chem.BondType.TRIPLE,'AROM':Chem.BondType.AROMATIC}[r.value_order]
        rw.AddBond(idx[r.atom_id_1],idx[r.atom_id_2],bt)
ccdmol=rw.GetMol()
try:
    Chem.SanitizeMol(ccdmol)
    print('CCD SMILES',Chem.MolToSmiles(ccdmol),'InChIKey',Chem.MolToInchiKey(ccdmol),'formula',rdMolDescriptors.CalcMolFormula(ccdmol))
    print('GRAPH/InChIKey identical to PubChem rentosertib:',Chem.MolToInchiKey(ccdmol)==inchi)
except Exception as e: print('CCD sanitize failed',e)

# validation report ligand density stats
import re
xml=gzip.open(f'{D}/8ZML_validation.xml.gz','rt').read()
for line in xml.splitlines():
    if 'A1D8H' in line:
        print('Validation', {k:v for k,v in re.findall(r'(\w+)="([^"]+)"',line) if k in ['rscc','rsr','owab','avgoccu','chain','resnum','EDIAm','rsrz']})

import gemmi,sys,os
from rdkit import Chem
cc,out=sys.argv[1],sys.argv[2]
b=gemmi.cif.read_file(f'/app/data/pdb/{cc}.cif').sole_block()
at=b.find('_chem_comp_atom.',['atom_id','type_symbol','charge','model_Cartn_x','model_Cartn_y','model_Cartn_z'])
bt=b.find('_chem_comp_bond.',['atom_id_1','atom_id_2','value_order'])
atoms=[list(row) for row in at]; bonds=[list(row) for row in bt]
idx={a[0]:i+1 for i,a in enumerate(atoms)}
lines=[cc,'  Codex ligand from RCSB CCD','']
lines.append(f'{len(atoms):3d}{len(bonds):3d}  0  0  0  0  0  0  0  0999 V2000')
for a in atoms:
    ch=int(float(a[2]))
    lines.append(f'{float(a[3]):10.4f}{float(a[4]):10.4f}{float(a[5]):10.4f} {a[1]:<3} 0  0  0  0  0  0  0  0  0  0  0  0')
for bo in bonds:
    order={'SING':1,'DOUB':2,'TRIP':3,'AROM':4}[bo[2]]
    lines.append(f'{idx[bo[0]]:3d}{idx[bo[1]]:3d}{order:3d}  0  0  0  0')
lines.append('M  END'); lines.append('$$$$')
molblock='\n'.join(lines)+'\n'
m=Chem.MolFromMolBlock(molblock,removeHs=False,sanitize=True)
if m is None: raise RuntimeError('RDKit failed '+cc)
Chem.AssignStereochemistryFrom3D(m)
m.SetProp('_Name',cc)
w=Chem.SDWriter(out); w.write(m); w.close()
print(cc,'atoms',m.GetNumAtoms(),'heavy',m.GetNumHeavyAtoms(),'bonds',m.GetNumBonds(),'SMILES',Chem.MolToSmiles(Chem.RemoveHs(m)),out)

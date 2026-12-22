import gemmi,numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem,rdMolDescriptors
b=gemmi.cif.read_file('data/5EH_doxepin.cif').sole_block()
def loop(prefix):
 for it in b:
  if it.loop is not None and it.loop.tags[0].startswith(prefix):
   tags=list(it.loop.tags); lp=it.loop; return [dict(zip(tags,[lp[i,j] for j in range(len(tags))])) for i in range(lp.length())]
atoms=loop('_chem_comp_atom'); bonds=loop('_chem_comp_bond')
print('atoms',len(atoms),'bonds',len(bonds))
print('first atom',atoms[0]); print('first bond',bonds[0])
rw=Chem.RWMol(); idx={}
for a in atoms:
 if a['_chem_comp_atom.type_symbol']=='H': continue
 at=Chem.Atom(a['_chem_comp_atom.type_symbol']); at.SetProp('name',a['_chem_comp_atom.atom_id'])
 idx[a['_chem_comp_atom.atom_id']]=rw.AddAtom(at)
order={'SING':Chem.BondType.SINGLE,'DOUB':Chem.BondType.DOUBLE,'TRIP':Chem.BondType.TRIPLE,'AROM':Chem.BondType.AROMATIC}
for bo in bonds:
 n1,n2=bo['_chem_comp_bond.atom_id_1'],bo['_chem_comp_bond.atom_id_2']
 if n1 in idx and n2 in idx: rw.AddBond(idx[n1],idx[n2],order[bo['_chem_comp_bond.value_order']])
m=rw.GetMol(); Chem.SanitizeMol(m); print('sanitized',Chem.MolToSmiles(m),rdMolDescriptors.CalcMolFormula(m),m.GetNumAtoms())
# crystal coordinates from PDB HETATM 5EH, by atom name
coords={}
for line in open('data/3RZE.pdb'):
 if line.startswith('HETATM') and line[17:20]=='5EH' and line[12:16].strip() not in ['H']:
  coords[line[12:16].strip()]=[float(line[30:38]),float(line[38:46]),float(line[46:54])]
print('crystal coords',len(coords),'first',list(coords.items())[:2])
conf=Chem.Conformer(m.GetNumAtoms())
for at in m.GetAtoms():
 n=at.GetProp('name'); conf.SetAtomPosition(at.GetIdx(),coords[n])
m.AddConformer(conf,assignId=True)
# protonate tertiary amine N
for at in m.GetAtoms():
 if at.GetSymbol()=='N' and at.GetDegree()==3 and at.GetFormalCharge()==0 and at.GetTotalNumHs()==0 and not at.GetIsAromatic():
  at.SetFormalCharge(1); at.SetNumExplicitHs(1); at.SetNoImplicit(False)
m=Chem.AddHs(m,addCoords=True)
print('protonated',Chem.MolToSmiles(m),rdMolDescriptors.CalcMolFormula(m),m.GetNumAtoms())
Chem.MolToMolFile(m,'analysis/ligands/doxepin_5EH_protonated.sdf')

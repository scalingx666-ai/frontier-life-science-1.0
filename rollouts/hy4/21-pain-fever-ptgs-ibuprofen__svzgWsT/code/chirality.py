import numpy as np, json
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
def d(p):
    x=MMCIF2Dict(f'/app/data/raw/{p}.cif')
    keys=['_atom_site.label_asym_id','_atom_site.auth_comp_id','_atom_site.label_atom_id','_atom_site.type_symbol',
          '_atom_site.Cartn_x','_atom_site.Cartn_y','_atom_site.Cartn_z','_atom_site.label_alt_id','_atom_site.group_PDB']
    return [r for r in zip(*[x[k] for k in keys]) if r[7] in ('.','A') and r[8]=='HETATM']
def chiral_sign(atoms,chain):
    a={r[2]:np.array([float(r[4]),float(r[5]),float(r[6])]) for r in atoms if r[1]=='IBP' and r[0]==chain and r[3]!='H'}
    c=a['C6']; v=[a[k]-c for k in ['C1','C7','C8']]
    return float(np.linalg.det(np.array(v))), a
# ideal coords from IBP.cif
x=MMCIF2Dict('/app/data/raw/IBP.cif')
n=len(x['_chem_comp_atom.atom_id'])
ideal={x['_chem_comp_atom.atom_id'][i]:np.array([float(x['_chem_comp_atom.pdbx_model_Cartn_x_ideal'][i]),float(x['_chem_comp_atom.pdbx_model_Cartn_y_ideal'][i]),float(x['_chem_comp_atom.pdbx_model_Cartn_z_ideal'][i])]) for i in range(n)}
c=ideal['C6']; s0=np.linalg.det(np.array([ideal[k]-c for k in ['C1','C7','C8']]))
print('IBP ideal chiral determinant (C1,C7,C8 around C6):',round(s0,3),'PDB stereo_config=S, InChIKey HEFNNWSXXWATRW-JTQLQIEISA-N')
for p in ['1EQG','4PH9','4RS0','8ET0']:
    atoms=d(p); info=json.load(open('tables/structure_contacts.json'))[p]
    for L in info['ligands']:
        s,a=chiral_sign(atoms,L['chain'])
        print(p,L['chain'],'det=',round(s,3),'same sign as (S) ideal?',np.sign(s)==np.sign(s0),'| n heavy atoms',len(a))

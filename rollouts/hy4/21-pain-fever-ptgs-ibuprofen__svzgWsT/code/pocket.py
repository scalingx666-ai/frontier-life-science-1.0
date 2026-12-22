import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import json
for p,targets in {'1EQG':[434,513,523],'4RS0':[434,513,523],'4PH9':[435,514,524],'8ET0':[434,513,523]}.items():
    d=MMCIF2Dict(f'/app/data/raw/{p}.cif')
    keys=['_atom_site.label_asym_id','_atom_site.auth_asym_id','_atom_site.auth_comp_id','_atom_site.auth_seq_id',
          '_atom_site.label_atom_id','_atom_site.type_symbol','_atom_site.Cartn_x','_atom_site.Cartn_y','_atom_site.Cartn_z',
          '_atom_site.label_alt_id','_atom_site.group_PDB']
    rows=list(zip(*[d[k] for k in keys])); rows=[r for r in rows if r[9] in ('.','A')]
    lig=json.load(open('tables/structure_contacts.json'))[p]['ligands'][0]['chain']
    L=np.array([[float(r[6]),float(r[7]),float(r[8])] for r in rows if r[2]=='IBP' and r[0]==lig and r[5]!='H'])
    print('===',p,'ligand atoms',len(L))
    for t in targets:
        a=[r for r in rows if r[3]==str(t) and r[10]=='ATOM' and r[5]!='H' and r[1]=='A']
        if not a: print('  res',t,'not in chain A'); continue
        P=np.array([[float(r[6]),float(r[7]),float(r[8])] for r in a])
        dist=np.linalg.norm(L[:,None,:]-P[None,:,:],axis=2)
        i,j=np.unravel_index(dist.argmin(),dist.shape)
        print(f"  res {a[0][2]}{t}: min ligand-atom distance={dist[i,j]:.2f} A (atom {a[j][4]}), side-chain(CB+) min={np.min(dist[:,[k for k,r in enumerate(a) if r[4] not in ('N','CA','C','O')]]):.2f} A")

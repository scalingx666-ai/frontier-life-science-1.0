import numpy as np, json
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
# Amber-like vdW params: Rmin/2 (A), epsilon (kcal/mol)
P={'C':(1.908,0.086),'N':(1.824,0.170),'O':(1.6612,0.210),'S':(2.0,0.250),'P':(2.1,0.200),'FE':(1.3,0.0)}
CONT=json.load(open('tables/structure_contacts.json'))
res={}
for p,info in CONT.items():
    d=MMCIF2Dict(f'/app/data/raw/{p}.cif')
    keys=['_atom_site.label_asym_id','_atom_site.auth_asym_id','_atom_site.auth_comp_id','_atom_site.auth_seq_id',
          '_atom_site.label_atom_id','_atom_site.type_symbol','_atom_site.Cartn_x','_atom_site.Cartn_y','_atom_site.Cartn_z',
          '_atom_site.label_alt_id','_atom_site.group_PDB','_atom_site.pdbx_PDB_model_num']
    rows=[x for x in zip(*[d[k] for k in keys]) if x[11]=='1' and x[9] in ('.','A')]
    # environment: protein ATOM + HEM cofactor of the ligand's auth chain
    out=[]
    for L in info['ligands']:
        lig=np.array(L['coords']); elems=[a[0].upper() for a in L['atom_names']]
        ligel=['O' if n.startswith('O') else ('N' if n.startswith('N') else 'C') for n in L['atom_names']]
        ach=next(x[1] for x in rows if x[0]==L['chain'] and x[2]=='IBP')
        env=[x for x in rows if x[5]!='H' and x[1]==ach and (x[10]=='ATOM' or x[2]=='HEM')]
        E=np.array([[float(x[6]),float(x[7]),float(x[8])] for x in env])
        EE=[x[5].upper() if x[5].upper() in P else 'C' for x in env]
        dd=np.linalg.norm(lig[:,None,:]-E[None,:,:],axis=2)
        e=0.0; nclose=0
        for i,j in zip(*np.where((dd<8.0)&(dd>0.1))):
            a,b=P[ligel[i]],P[EE[j]]
            Rij=a[0]+b[0]; eps=(a[1]*b[1])**0.5
            if eps<=0: continue
            r=dd[i,j]; e+=eps*((Rij/r)**12-2*(Rij/r)**6)
            if r<4.5: nclose+=1
        polar=[x[4] for x in L['polar']]
        out.append({'pdb':p,'chain':L['chain'],'res':info['resolution'],'vdW_kcal':round(e,2),'contacts':nclose,
                    'polar_n':len(L['polar']),'min_polar':min([x[4] for x in L['polar']]) if L['polar'] else None,
                    'n_shell':len(L['contacts'])})
    res[p]=out
    for o in out: print(o)
json.dump(res,open('tables/contact_energy.json','w'),indent=1)
v1=[o['vdW_kcal'] for o in res['1EQG']]; v2=[o['vdW_kcal'] for p in ['4PH9','4RS0','8ET0'] for o in res[p]]
print('COX-1 mean vdW',np.mean(v1),'range',min(v1),max(v1),'| COX-2 mean',np.mean(v2),'range',min(v2),max(v2),'| difference',np.mean(v2)-np.mean(v1))

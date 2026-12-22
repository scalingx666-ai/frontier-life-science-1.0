import numpy as np, pandas as pd
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

AA={'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'}
for pdb in ['6O2P','6O1V','8EIQ']:
    d=MMCIF2Dict(f'/app/data/raw/cif/{pdb}.cif')
    keys=[k for k in d if k.startswith('_atom_site.')]
    cols=[k[len('_atom_site.'):] for k in keys]
    atoms=pd.DataFrame({c: np.array(d[k],dtype=object) for c,k in zip(cols,keys)})
    for c in ['Cartn_x','Cartn_y','Cartn_z','auth_seq_id','label_seq_id']:
        atoms[c]=pd.to_numeric(atoms[c],errors='coerce')
    atoms=atoms[(atoms.type_symbol!='H') & (atoms.type_symbol!='D')].copy()
    atoms['xyz']=list(np.column_stack([atoms.Cartn_x,atoms.Cartn_y,atoms.Cartn_z]))
    print('\n###',pdb,'atoms',len(atoms),'models',atoms.pdbx_PDB_model_num.unique(),'ligands',sorted(atoms[~atoms.label_comp_id.isin(AA)].label_comp_id.unique()))
    for lig in sorted(set(atoms.loc[~atoms.label_comp_id.isin(AA),'label_comp_id'])):
        L=atoms[atoms.label_comp_id==lig]
        print(' ligand',lig,'instances',L.groupby(['label_asym_id','auth_asym_id','auth_seq_id'],dropna=False).size().to_dict(),'atoms',len(L),'model(s)',L.pdbx_PDB_model_num.unique())
        P=atoms[atoms.label_comp_id.isin(AA) & (atoms.label_asym_id=='A')]
        xyzP=np.array(P.xyz.tolist()); xyzL=np.array(L.xyz.tolist())
        dist=np.linalg.norm(xyzP[:,None,:]-xyzL[None,:,:],axis=2)
        nearest=np.min(dist,axis=1)
        P=P.assign(min_distance=nearest)
        contacts=(P.groupby(['auth_seq_id','auth_comp_id'],as_index=False).min_distance.min().sort_values('min_distance'))
        print('  nearest protein residues:',[(int(r.auth_seq_id),str(r.auth_comp_id),round(r.min_distance,2)) for _,r in contacts.head(20).iterrows()])
        for threshold in [4,4.5,5,6,8]:
            print('  residues <=',threshold,'Å:',','.join(f'{int(r.auth_seq_id)}{r.auth_comp_id}' for _,r in contacts[contacts.min_distance<=threshold].iterrows()))
        F=P[(P.auth_seq_id==312)&(P.auth_comp_id=='PHE')]
        if len(F):
            FL=np.linalg.norm(np.array(F.xyz.tolist())[:,None,:]-xyzL[None,:,:],axis=2)
            i,j=np.unravel_index(np.argmin(FL),FL.shape)
            Frow,Lrow=F.iloc[i],L.iloc[j]
            print('  F312 min distance:',round(FL[i,j],3),'Å',Frow.label_atom_id,'to',Lrow.label_atom_id,Lrow.label_comp_id,'ligand atoms <=5 Å:',int((FL<=5).sum()))
            print('  F312 atoms:',[(r.label_atom_id,round(np.min(np.linalg.norm(np.array([r.xyz])-xyzL,axis=1)),2)) for _,r in F.iterrows()])
    atoms.to_csv(f'/app/analysis/tables/{pdb}_atoms.tsv.gz',sep='\t',index=False)

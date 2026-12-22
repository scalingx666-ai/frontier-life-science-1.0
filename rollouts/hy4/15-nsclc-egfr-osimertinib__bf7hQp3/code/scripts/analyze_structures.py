from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import pandas as pd,numpy as np,json,pathlib
D=pathlib.Path('/app/data'); R=pathlib.Path('/app/analysis/results'); R.mkdir(exist_ok=True)
comps=json.load(open(D/'osimertinib_pdb_components.json'))
rows=[]; all_contacts=[]
for c in comps:
    pdb=c['pdb']; comp=c['comp']
    d=MMCIF2Dict(D/f'{pdb}.cif')
    a=pd.DataFrame({k.replace('_atom_site.',''):v for k,v in d.items() if k.startswith('_atom_site.')})
    for col in ['Cartn_x','Cartn_y','Cartn_z']: a[col]=a[col].astype(float)
    a['type_symbol']=a.type_symbol.str.upper()
    lig=a[(a.group_PDB=='HETATM')&(a.label_comp_id==comp)&(a.type_symbol!='H')].copy()
    prot=a[(a.group_PDB=='ATOM')&(a.type_symbol!='H')].copy()
    # covalent-connection annotation
    conn=0; conn_detail=[]
    nconn=len(d.get('_struct_conn.conn_type_id',[]))
    for i in range(nconn):
      if d['_struct_conn.conn_type_id'][i].lower()=='covale':
        pair=(d.get('_struct_conn.ptnr1_label_comp_id',['']*nconn)[i],d.get('_struct_conn.ptnr1_label_atom_id',['']*nconn)[i],d.get('_struct_conn.ptnr1_auth_seq_id',['']*nconn)[i],
              d.get('_struct_conn.ptnr2_label_comp_id',['']*nconn)[i],d.get('_struct_conn.ptnr2_label_atom_id',['']*nconn)[i],d.get('_struct_conn.ptnr2_auth_seq_id',['']*nconn)[i])
        conn_detail.append(pair)
        if comp in (pair[0],pair[3]): conn+=1
    # nearest approach of ligand to residue 797 side-chain heteroatom
    r797=prot[(prot.auth_seq_id=='797')&(prot.label_atom_id.isin(['SG','OG']))]
    mincovalent=np.nan; atom797=''
    if len(r797):
      P=r797[['Cartn_x','Cartn_y','Cartn_z']].values; L=lig[['Cartn_x','Cartn_y','Cartn_z']].values
      dist=np.sqrt(((L[:,None,:]-P[None,:,:])**2).sum(-1)); k=np.unravel_index(np.argmin(dist),dist.shape)
      mincovalent=dist[k]; atom797=lig.label_atom_id.values[k[0]]
    # residue-level contacts <=4 A
    lp=lig[['Cartn_x','Cartn_y','Cartn_z']].values; pp=prot[['Cartn_x','Cartn_y','Cartn_z']].values
    dm=np.sqrt(((lp[:,None,:]-pp[None,:,:])**2).sum(-1)); ii,jj=np.where(dm<=4.0)
    ct=pd.DataFrame({'pdb':pdb,'lig_atom':lig.label_atom_id.values[ii],'prot_atom':prot.label_atom_id.values[jj],
                     'prot_comp':prot.auth_comp_id.values[jj],'prot_seq':prot.auth_seq_id.values[jj],'dist':dm[ii,jj]})
    all_contacts.append(ct)
    residues=sorted(set(ct.prot_comp+' '+ct.prot_seq),key=lambda s:int(s.split()[1]))
    rows.append(dict(pdb=pdb,resolution=c['resolution'][0],lig_heavy_atoms=len(lig),protein_heavy_atoms=len(prot),
                     contact_pairs=len(ct),contact_residues=len(residues),residues=';'.join(residues),
                     cys797_sidechain='present' if len(r797) else 'absent_or_C797S',closest_797_heteroatom=atom797,
                     min_distance_797_A=mincovalent,covalent_connections_involving_ligand=conn,covalent_detail=json.dumps(conn_detail)))
S=pd.DataFrame(rows); S.to_csv(R/'pdb_osimertinib_contacts.csv',index=False)
pd.concat(all_contacts).to_csv(R/'pdb_osimertinib_contact_pairs.csv',index=False)
pd.set_option('display.width',250)
print(S[['pdb','resolution','lig_heavy_atoms','contact_pairs','contact_residues','cys797_sidechain','closest_797_heteroatom','min_distance_797_A','covalent_connections_involving_ligand']].to_string(index=False))
print('\n4ZAU residues',S[S.pdb=='4ZAU'].residues.iloc[0])
print('\n6JWL residues',S[S.pdb=='6JWL'].residues.iloc[0])
print('\ncovalent annotation examples'); print(S[S.covalent_connections_involving_ligand>0][['pdb','covalent_detail']].to_string(index=False))

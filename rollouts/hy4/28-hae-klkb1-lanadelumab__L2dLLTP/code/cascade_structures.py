"""Raw structural/sequence evidence for the bradykinin-generating protease cascade."""
import json,numpy as np,pandas as pd,gemmi
from structure_utils import atoms,subset,sasa,contacts
D='/app/analysis/data'; T='/app/analysis/tables'
def load(p):
    s=gemmi.read_structure(f'{D}/{p}.cif'); s.setup_entities(); s.remove_hydrogens(); s.remove_waters(); return s
def iface(pdb,chains_a,chains_b,cut=4.0):
    st=load(pdb); d=atoms(st,chains=chains_a+chains_b)
    A=subset(d,np.isin(d['chain'],chains_a)); B=subset(d,np.isin(d['chain'],chains_b))
    ia,ib,dist=contacts(A,B,cut); sa=sasa(A,480); sb=sasa(B,480)
    sc=sasa(dict(xyz=np.vstack([A['xyz'],B['xyz']]),radius=np.concatenate([A['radius'],B['radius']])),480)
    bsa=(sa.sum()+sb.sum()-sc.sum())/2
    hb=(dist<3.5)&np.isin(A['element'][ia],['N','O'])&np.isin(B['element'][ib],['N','O'])
    return dict(pdb=pdb,chains_a='+'.join(chains_a),chains_b='+'.join(chains_b),
        n_atom_pairs=len(dist),n_hbonds=int(hb.sum()),BSA=bsa,min_dist=dist.min(),
        a_residues=len(set(zip(A['chain'][ia],A['resnum'][ia]))),
        b_residues=len(set(zip(B['chain'][ib],B['resnum'][ib]))))

rows=[]
rows.append(dict(complex='KLKB1_Apple_domains__KNG1_peptides',**iface('7QOX',['A','B'],['C','D'])))
rows.append(dict(complex='F11_Apple_domains__KNG1_peptides',**iface('7QOT',['A','B'],['C','D'])))
rows.append(dict(complex='C1_INH__C1s_Michaelis_complex',**iface('8W18',['I'],['A','B'])))
rows.append(dict(complex='BDKRB2__bradykinin_peptide',**iface('7F2O',['R'],['D'])))
c=pd.DataFrame(rows); c.to_csv(T+'/cascade_interfaces.tsv',sep='\t',index=False); print(c.to_string(index=False,float_format=lambda x:f'{x:.2f}'))

# C1-INH reactive-loop Arg466 vs C1s S1-pocket acidic residues
st=load('8W18'); d=atoms(st)
arg=subset(d,(d['chain']=='I')&(d['resnum']==466)&np.isin(d['atom'],['CZ','NH1','NH2']))
print('\nC1-INH Arg466 guanidinium atoms',len(arg['xyz']))
B=subset(d,d['chain']=='B')
tree=__import__('scipy.spatial',fromlist=['cKDTree']).cKDTree(B['xyz'])
dd,ii=tree.query(arg['xyz'])
for x,y,z in zip(arg['atom'],dd,ii): print(' ',x,'nearest C1s chain B',B['resname'][z],B['resnum'][z],B['atom'][z],round(y,2))
# acidic residues within 5 A of Arg466 guanidinium
near=np.unique(np.concatenate([tree.query_ball_point(p,5.0) for p in arg['xyz']]))
sel=np.array([i for i in near if B['resname'][i] in ('ASP','GLU')])
print('acidic C1s residues within 5 A:',[(B['resname'][i],B['resnum'][i]) for i in sel])

# --- UniProt feature summary + cleavage-junction P1 residues ---
feats=[]
for g in ['KLKB1','SERPING1','F12','KNG1','F11','PLG','F2','F10']:
    x=json.load(open(f'{D}/uniprot/{g}.json')); s=x['sequence']['value']
    for f in x['features']:
        if f['type'] in ['Chain','Peptide','Site','Active site','Domain'] and (f['type']!='Domain' or 'Peptidase S1' in f.get('description','') or 'Apple' in f.get('description','')):
            a=f['location']['start']['value']; b=f['location']['end']['value']
            feats.append(dict(gene=g,uniprot=x['primaryAccession'],type=f['type'],start=a,end=b,
                              description=f.get('description',''),seq=s[a-1:b] if b-a<25 else ''))
ft=pd.DataFrame(feats); ft.to_csv(T+'/uniprot_cascade_features.tsv',sep='\t',index=False)
k=json.load(open(f'{D}/uniprot/KNG1.json'))['sequence']['value']
print('\nKNG1 370-395:',k[369:395],'bradykinin 381-389 =',k[380:389])
print('kallikrein cleavage P1 residues: 379 =',k[378],'(379|380), 389 =',k[388],'(389|390)')
ser=json.load(open(f'{D}/uniprot/SERPING1.json'))['sequence']['value']
print('SERPING1 460-470:',ser[459:470],'reactive-bond P1 (466) =',ser[465])

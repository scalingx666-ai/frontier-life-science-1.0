import requests, json, numpy as np, os
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Align import PairwiseAligner, substitution_matrices
D='/app/data/cif'
pdb='1UDT'; f=f'{D}/{pdb}.cif'
if not os.path.exists(f): open(f,'wb').write(requests.get(f'https://files.rcsb.org/download/{pdb}.cif',timeout=60).content)
d=MMCIF2Dict(f)
n=len(d['_atom_site.id'])
prot=[]; lig=[]
for i in range(n):
    if d['_atom_site.type_symbol'][i]=='H': continue
    xyz=np.array([float(d['_atom_site.Cartn_x'][i]),float(d['_atom_site.Cartn_y'][i]),float(d['_atom_site.Cartn_z'][i])])
    rec=(xyz,d['_atom_site.auth_asym_id'][i],d['_atom_site.auth_seq_id'][i],d['_atom_site.auth_comp_id'][i],d['_atom_site.label_atom_id'][i])
    if d['_atom_site.label_comp_id'][i]=='VIA': lig.append(rec)
    elif d['_atom_site.group_PDB'][i]=='ATOM': prot.append(rec)
P=np.array([r[0] for r in prot]); L=np.array([r[0] for r in lig])
dist=np.linalg.norm(L[:,None,:]-P[None,:,:],axis=2)
contacts=sorted(set((prot[j][1],prot[j][2],prot[j][3],round(float(dist[:,j].min()),2)) for j in range(len(prot)) if dist[:,j].min()<4.5),key=lambda x:int(x[1]))
print('VIA atoms',len(lig),'protein atoms',len(prot),'contact residues <4.5A',len(contacts))
print(contacts)
# UniProt records
U={}
for acc in ['P10636','O76074']:
    r=requests.get(f'https://rest.uniprot.org/uniprotkb/{acc}.json',timeout=60).json()
    U[acc]=r
    seq=r['sequence']['value']; feats=r.get('features',[])
    print('UNIPROT',acc,r['proteinDescription']['recommendedName']['fullName']['value'],'length',len(seq))
    dom=[(x['type'],x.get('description'),x['location']['start']['value'],x['location']['end']['value']) for x in feats if x['type'] in ('Domain','Region','Repeat','Motif')]
    print(' domains/regions/repeats',dom[:20],'n',len(dom))
    print(' xref Pfam',[x['id'] for x in r.get('uniProtKBCrossReferences',[]) if x['database']=='Pfam'][:20])
    print(' xref InterPro',[x['id'] for x in r.get('uniProtKBCrossReferences',[]) if x['database']=='InterPro'][:20])
# local alignment of MAPT vs PDE5A and positive control PDE5A vs PDE4B (Q07343? fetch by gene)
r=requests.get('https://rest.uniprot.org/uniprotkb/search?query=gene:PDE4B+AND+organism_id:9606+AND+reviewed:true&format=json&size=1',timeout=60).json()
pde4=r['results'][0]; print('PDE4B acc',pde4['primaryAccession'],'len',len(pde4['sequence']['value']))
seqs={'MAPT':U['P10636']['sequence']['value'],'PDE5A':U['O76074']['sequence']['value'],'PDE4B':pde4['sequence']['value']}
a=PairwiseAligner(); a.mode='local'; a.substitution_matrix=substitution_matrices.load('BLOSUM62'); a.open_gap_score=-11; a.extend_gap_score=-1
for x,y in [('MAPT','PDE5A'),('PDE5A','PDE4B'),('MAPT','PDE4B')]:
    al=a.align(seqs[x],seqs[y])[0]
    # aligned blocks identity
    same=tot=0
    for (s1,e1),(s2,e2) in zip(al.aligned[0],al.aligned[1]):
        for k in range(e1-s1):
            tot+=1; same+= seqs[x][s1+k]==seqs[y][s2+k]
    print('ALIGN',x,y,'score',round(al.score,1),'aligned',tot,'identity',round(same/tot,4) if tot else None)

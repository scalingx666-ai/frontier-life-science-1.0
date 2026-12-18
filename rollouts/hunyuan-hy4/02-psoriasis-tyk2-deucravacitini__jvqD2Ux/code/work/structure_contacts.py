from Bio.PDB import MMCIFParser
import numpy as np, pandas as pd
p=MMCIFParser(QUIET=True); s=p.get_structure('6NZP','raw/6NZP.cif'); m=s[0]
lig=[]; prot=[]
for ch in m:
    for res in ch:
        if res.resname=='LB7':
            for a in res: lig.append((ch.id,res.id[1],a.name,a.coord,a.element))
        elif res.id[0]==' ' :
            for a in res: prot.append((ch.id,res.id[1],res.resname,a.name,a.coord,a.element))
print('chains',[c.id for c in m]); print('ligand atoms',len(lig),'protein atoms',len(prot))
L=np.array([x[3] for x in lig]); P=np.array([x[4] for x in prot])
D=np.linalg.norm(L[:,None,:]-P[None,:,:],axis=2)
contacts=[]
for i in range(len(lig)):
    for j in np.where(D[i]<4.0)[0]:
        contacts.append(dict(ligatom=lig[i][2],ligel=lig[i][4],chain=prot[j][0],resnum=prot[j][1],res=prot[j][2],atom=prot[j][3],protel=prot[j][5],dist=float(D[i,j])))
c=pd.DataFrame(contacts)
c.to_csv('tables/6NZP_LB7_contacts.tsv',sep='\t',index=False)
g=c.groupby(['chain','resnum','res']).agg(n_atom_pairs=('dist','size'),min_dist=('dist','min')).reset_index().sort_values('min_dist')
print('residues within 4 A:'); print(g.to_string(index=False))
Dpair={'N':'O','O':'N','S':'O','O':'S'}
hb=[]
for r in contacts:
    a,b=r['ligel'],r['protel']
    if a in ('N','O','S') and b in ('N','O','S') and r['dist']<3.6 and not (a==b=='N') and not (a==b=='O'):
        hb.append((r['ligatom'],r['chain'],r['resnum'],r['res'],r['atom'],round(r['dist'],2)))
print('putative H-bonds/polar contacts (<3.6A):'); [print(x) for x in sorted(hb,key=lambda z:z[-1])]
print('ligand heavy atom count',len([x for x in lig if x[4]!='H']))

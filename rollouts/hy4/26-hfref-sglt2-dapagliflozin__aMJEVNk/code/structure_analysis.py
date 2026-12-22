import gemmi, numpy as np, json, math, os
D='/app/analysis/data'

def load(pdb):
    st=gemmi.read_structure(f'{D}/{pdb}.cif.gz')
    st.setup_entities()
    return st

def atom_arrays(st, chain=None, het=False):
    out=[]
    model=st[0]
    for ch in model:
        if chain and ch.name!=chain: continue
        for res in ch:
            ishet = res.het_flag=='H'
            if het != ishet: continue
            for at in res:
                if at.element.name in ('H','D'): continue
                out.append(dict(chain=ch.name, res=res.name, seq=res.seqid.num, icode=res.seqid.icode.strip(), atom=at.name,
                                elem=at.element.name, x=at.pos.x,y=at.pos.y,z=at.pos.z, het=res.het_flag))
    return out

st=load('8HEZ')
print('8HEZ chains',len(st[0]))
for ch in st[0]:
    residues=[r for r in ch]
    het=[r for r in residues if r.het_flag=='H']
    print('chain',ch.name,'nres',len(residues),'first',residues[0].name,residues[0].seqid.num,'last',residues[-1].name,residues[-1].seqid.num,'het',[(r.name,r.seqid.num) for r in het])
lig=[a for a in atom_arrays(st,het=True) if a['res']=='LE6']
prot=[a for a in atom_arrays(st,het=False)]
ions=[a for a in atom_arrays(st,het=True) if a['res']!='LE6']
print('LE6 atoms',len(lig),'chain set',set(a['chain'] for a in lig),'protein atoms',len(prot),'other het',[(a['res'],a['chain'],a['seq']) for a in ions][:20])
coords=lambda arr: np.array([[a['x'],a['y'],a['z']] for a in arr])
L=coords(lig); P=coords(prot)
Dmat=np.linalg.norm(L[:,None,:]-P[None,:,:],axis=2)
contacts=[]
for i,j in zip(*np.where(Dmat<=5.0)):
    contacts.append((float(Dmat[i,j]),lig[i],prot[j]))
contacts.sort(key=lambda x:x[0])
out=[]
for d,l,p in contacts:
    out.append(dict(dist=round(d,2),lig_atom=l['atom'],lig_elem=l['elem'],res=p['res'],seq=p['seq'],chain=p['chain'],atom=p['atom'],elem=p['elem']))
json.dump(out,open('/app/analysis/LE6_contacts_5A.json','w'),indent=2)
print('\nALL <=4.0 A atom pairs:')
for c in out:
    if c['dist']<=4.0: print(f"{c['dist']:.2f} LE6:{c['lig_atom']:<4} {c['res']}{c['seq']}:{c['atom']:<4} ({c['elem']}-{c['lig_elem']})")
print('\nResidue min distances <=5 A:')
seen={}
for c in out:
    key=(c['chain'],c['res'],c['seq'])
    seen.setdefault(key,[c['dist'],0,[]]); seen[key][1]+=1; seen[key][2].append(c['lig_atom']+'-'+c['atom'])
for k,v in sorted(seen.items(),key=lambda x:x[1][0]): print(k,round(v[0],2),'pairs',v[1],','.join(v[2][:4]))
# H-bond-like heteroatom-heteroatom pairs <= 3.6 A
print('\nPotential polar/H-bond pairs <=3.6 A:')
for c in out:
    if c['dist']<=3.6 and c['elem'] in 'NOS' and c['lig_elem'] in 'NOS': print(c['dist'],'LE6',c['lig_atom'],c['res'],c['seq'],c['atom'])

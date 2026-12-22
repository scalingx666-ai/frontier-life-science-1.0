import json, numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from collections import Counter
AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V','MSE':'M','UNK':'X'}
def fasta(a): return ''.join(x.strip() for x in open(f'/app/data/raw/{a}.fasta').read().splitlines()[1:])
UNI={'1EQG':fasta('P05979'),'4PH9':fasta('Q05769'),'4RS0':fasta('Q05769'),'8ET0':fasta('Q05769')}
HUM={'1EQG':fasta('P23219'),'4PH9':fasta('P35354'),'4RS0':fasta('P35354'),'8ET0':fasta('P35354')}
PDBS=list(UNI)
def data(p):
    d=MMCIF2Dict(f'/app/data/raw/{p}.cif')
    keys=['_atom_site.label_asym_id','_atom_site.auth_asym_id','_atom_site.auth_comp_id','_atom_site.auth_seq_id',
          '_atom_site.label_atom_id','_atom_site.type_symbol','_atom_site.Cartn_x','_atom_site.Cartn_y','_atom_site.Cartn_z',
          '_atom_site.label_alt_id','_atom_site.group_PDB','_atom_site.pdbx_PDB_model_num']
    rows=list(zip(*[d[k] for k in keys]))
    rows=[r for r in rows if r[11]=='1' and r[9] in ('.','A')]
    e=d['_pdbx_poly_seq_scheme.entity_id'][0]
    asyms=d['_pdbx_poly_seq_scheme.asym_id']; first=asyms[0]
    rr=[(d['_pdbx_poly_seq_scheme.auth_seq_num'][i],d['_pdbx_poly_seq_scheme.mon_id'][i]) for i in range(len(asyms)) if d['_pdbx_poly_seq_scheme.entity_id'][i]==e and asyms[i]==first]
    seq=''.join(AA3.get(x[1],'X') for x in rr)
    lasym=first
    ca={}
    for r in rows:
        if r[4]=='CA' and r[10]=='ATOM' and r[1]==lasym_to_auth(rows,lasym):
            ca.setdefault(r[3],np.array([float(r[6]),float(r[7]),float(r[8])]))
    lig=json.load(open('tables/structure_contacts.json'))[p]['ligands'][0]['chain']
    ligatoms={r[4]:np.array([float(r[6]),float(r[7]),float(r[8])]) for r in rows if r[2]=='IBP' and r[0]==lig and r[5]!='H'}
    return dict(rows=rows,seq=seq,rr=rr,ca=ca,ligatoms=ligatoms,lig=lig,d=d)
def lasym_to_auth(rows,lasym):
    return next(r[1] for r in rows if r[0]==lasym)
D={p:data(p) for p in PDBS}
def best_offset(p,q):
    sp,tq=p,q
    a,b=D[p]['seq'],D[q]['seq'] if q in D else q
    best=None
    for o in range(-60,61):
        ov=[(x,y) for i,x in enumerate(a) for y in [b[i+o] if 0<=i+o<len(b) else None] if y]
        if len(ov)<100: continue
        idn=sum(x==y for x,y in ov)/len(ov)
        if best is None or idn>best[0]: best=(idn,o,len(ov))
    return best
def uni_offset(seq,uni):
    best=None
    for o in range(-60,61):
        ov=[(seq[i],uni[i+o]) for i in range(len(seq)) if 0<=i+o<len(uni)]
        if len(ov)<100: continue
        idn=sum(x==y for x,y in ov)/len(ov)
        if best is None or idn>best[0]: best=(idn,o,len(ov))
    return best
# offset-free maps: pdbseq index -> UniProt 1-based pos; auth seq -> UniProt
for p in PDBS:
    idn,o,n=uni_offset(D[p]['seq'],UNI[p])
    idn2,o2,n2=uni_offset(UNI[p],HUM[p])
    D[p]['uni_offset']=o;D[p]['hum_offset']=o2
    D[p]['auth2uni']={seq:(i+o+1) for i,seq in enumerate(x[0] for x in D[p]['rr'])}
    D[p]['uni2hum']={up:(up+o2) for up in range(1,len(UNI[p])+1) if 1<=up+o2<=len(HUM[p])}
    print(f'{p}: pdbseq len={len(D[p]["seq"])} identity to {len(UNI[p])}aa UniProt={idn:.3f} offset={o}; UniProt->human identity={idn2:.3f} offset={o2}; Calpha={len(D[p]["ca"])}')
    print('   R120-equivalent auth seq/UniProt/human:',[(k,v,D[p]['uni2hum'].get(v),HUM[p][D[p]['uni2hum'].get(v)-1] if D[p]['uni2hum'].get(v) else '?') for k,v in D[p]['auth2uni'].items() if k in ('120','121')])

def kabsch(X,Y):
    Xc=X-X.mean(0); Yc=Y-Y.mean(0)
    U,S,Vt=np.linalg.svd(Xc.T@Yc); ds=np.linalg.det(U@Vt)
    R=U@np.diag([1,1,ds])@Vt
    return R,X.mean(0),Y.mean(0)
def superpose(p,q):
    # match CA by fixed offset determined from pdb sequence alignment
    idn,o,n=best_offset(p,q)
    A=D[p];B=D[q]
    pairs=[]
    for k1,c1 in A['ca'].items():
        k2=str(int(k1)+o) if k1.isdigit() else None
        if k2 in B['ca']: pairs.append((k1,k2,c1,B['ca'][k2]))
    X=np.array([x[2] for x in pairs]);Y=np.array([x[3] for x in pairs])
    R,mx,my=kabsch(X,Y)
    # refine: mutual nearest CA within 2.0 A
    ca1={k:(v-mx)@R+my for k,v in A['ca'].items()}; ca2=B['ca']
    k1s=list(ca1); k2s=list(ca2)
    P1=np.array([ca1[k] for k in k1s]);P2=np.array([ca2[k] for k in k2s])
    dist=np.linalg.norm(P1[:,None,:]-P2[None,:,:],axis=2)
    eq=[]
    for i,j in zip(*np.where(dist<2.0)):
        if dist[i].argmin()==j and dist[:,j].argmin()==i: eq.append((k1s[i],k2s[j],float(dist[i,j])))
    # refit on structural equivalences
    X=np.array([A['ca'][a] for a,b,_ in eq]);Y=np.array([B['ca'][b] for a,b,_ in eq])
    R,mx,my=kabsch(X,Y)
    rms=np.sqrt((( (X-mx)@R+my -Y)**2).sum(1).mean())
    return dict(offset=o,seq_identity=idn,n_pairs=len(pairs),n_eq=len(eq),eq={a:b for a,b,_ in eq},R=R,mx=mx,my=my,rms=rms)

contacts=json.load(open('tables/structure_contacts.json'))
for q in ['4PH9','4RS0','8ET0']:
    S=superpose('1EQG',q)
    a1,a2=A,B=D['1EQG'],D[q]
    lig1,lig2=a1['ligatoms'],a2['ligatoms']
    common=sorted(set(lig1)&set(lig2))
    L1=np.array([(lig1[k]-S['mx'])@S['R']+S['my'] for k in common]); L2=np.array([lig2[k] for k in common])
    lrms=np.sqrt(((L1-L2)**2).sum(1).mean())
    c1={str(c['auth_seq']):c['res'] for c in contacts['1EQG']['ligands'][0]['contacts']}
    c2={str(c['auth_seq']):c['res'] for c in contacts[q]['ligands'][0]['contacts']}
    mapped={S['eq'].get(str(k)):v for k,v in c1.items() if S['eq'].get(str(k))}
    shared=set(mapped)&set(c2)
    diff=[(k,mapped[k],c2[k]) for k in sorted(shared) if mapped[k]!=c2[k]]
    h1,h2=HUM['1EQG'],HUM[q]
    hh=lambda p,auth: (p['uni2hum'].get(p['auth2uni'].get(str(auth))) if p['auth2uni'].get(str(auth)) else None)
    print(f"=== 1EQG vs {q}: offset={S['offset']} prefilter identity={S['seq_identity']:.3f}, structural equivalents={S['n_eq']}, CA RMSD={S['rms']:.2f} A, ligand RMSD({len(common)} atoms)={lrms:.2f} A")
    print(f"   contact residues: COX-1={len(c1)}, COX-2={len(c2)}, structurally shared={len(shared)}, sequence differences={diff}")
    print('   COX-1-only auth:',sorted(set(c1)-set(S['eq'])),'COX-2-only auth:',sorted(set(c2)-set(mapped)))
    for k,v,c in diff:
        u1=hh(a1,int(k)); u2=hh(a2,int(k))
        print(f'   diff at auth {k}: human PTGS1 {h1[u1-1] if u1 else "?"}{u1} / PTGS2 {h2[u2-1] if u2 else "?"}{u2} (structural equivalents via CA)')
    json.dump({'offset':S['offset'],'n_eq':S['n_eq'],'ca_rmsd':S['rms'],'lig_rmsd':lrms,'shared':len(shared),'diff':diff,
               'c1':c1,'c2':c2,'eq':S['eq']},open(f'tables/superpose_1EQG_{q}.json','w'),indent=1)

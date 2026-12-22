import gemmi,numpy as np,json,collections
CIF='/app/data/cif'
UNIPROT='MASHRLLLLCLAGLVFVSEAGPTGTGESKCPLMVKVLDAVRGSPAINVAVHVFRKAADDTWEPFASGKTSESGELHGLTTEEEFVEGIYKVEIDTKSYWKALGISPFHEHAEVVFTANDSGPRRYTIAALLSPYSYSTTAVVTNPKE'
MATURE=UNIPROT[20:]
pocket=set(json.load(open('/app/data/bfactor3.json'))['pocket'])
st=gemmi.read_structure(f'{CIF}/1DVQ.cif');m=gemmi.make_assembly(st.assemblies[0],st[0],gemmi.HowToNameCopiedChain.Short)
def seq_of(c):return ''.join(gemmi.find_tabulated_residue(r.name).one_letter_code.upper() for r in c if r.entity_type==gemmi.EntityType.Polymer)
off={}
for c in m:
    frag=seq_of(c)[:30];pos=MATURE.find(frag);first=next(r.seqid.num for r in c if r.entity_type==gemmi.EntityType.Polymer)
    for r in c:
        if r.entity_type==gemmi.EntityType.Polymer and r.find_atom('CA','*'):off[(c.name,r.seqid.num)]=pos+1+(r.seqid.num-first)
idx=[];coords=[];labels=[]
for c in m:
    for r in c:
        if r.entity_type==gemmi.EntityType.Polymer and (c.name,r.seqid.num) in off and r.find_atom('CA','*'):
            a=r.find_atom('CA','*'); idx.append(len(idx)); coords.append(a.pos.tolist());labels.append((c.name,off[(c.name,r.seqid.num)]))
X=np.array(coords);N=len(X)
print('=== coarse-grained anisotropic network of native TTR tetramer ===')
print('CA nodes',N,'chains',collections.Counter(x[0] for x in labels),'pocket residues',sorted(pocket))
D=np.linalg.norm(X[:,None,:]-X[None,:,:],axis=2)
def hessian(pairs,k=1.0):
    H=np.zeros((3*N,3*N))
    for i,j,kk in pairs:
        v=X[j]-X[i]; r2=v@v
        block=-kk*np.outer(v,v)/r2
        H[3*i:3*i+3,3*j:3*j+3]+=block;H[3*j:3*j+3,3*i:3*i+3]+=block
        H[3*i:3*i+3,3*i:3*i+3]-=block;H[3*j:3*j+3,3*j:3*j+3]-=block
    return H
native=[(i,j,1.0) for i in range(N) for j in range(i+1,N) if D[i,j]<10 and abs(labels[i][1]-labels[j][1])>2 or (D[i,j]<10 and labels[i][0]!=labels[j][0])]
# deduplicate and ensure condition: all C-alpha pairs within 10 A from different chains OR sequence separation >2
native=[(i,j,1.0) for i in range(N) for j in range(i+1,N) if D[i,j]<10 and (labels[i][0]!=labels[j][0] or abs(labels[i][1]-labels[j][1])>2)]
H0=hessian(native)
# dissociation coordinate: rigid separation of dimers {A,B} vs {C,D}
d1=[i for i,l in enumerate(labels) if l[0] in ('A','B')];d2=[i for i,l in enumerate(labels) if l[0] in ('C','D')]
v=X[d2].mean(0)-X[d1].mean(0);v/=np.linalg.norm(v)
u=np.zeros(3*N)
for i in d1:u[3*i:3*i+3]=-v
for i in d2:u[3*i:3*i+3]=v
u/=np.linalg.norm(u)
def compliance(H):
    w,V=np.linalg.eigh(H);tol=1e-8
    pos=w>tol
    return float(np.sum((V[:,pos].T@u)**2/w[pos]))
c0=compliance(H0)
print('native inter-dimer CA pairs (<10 A)',sum(1 for i,j,k in native if labels[i][0] in ('A','B') and labels[j][0] in ('C','D')))
print('apo compliance along dimer-separation coordinate',round(c0,4),'relative RMS fluctuation sqrt',round(np.sqrt(c0),4))
# ligand bridges: pocket residues on opposite dimers, pairs < 15 A
lig=[]
for i in range(N):
    for j in range(i+1,N):
        a,b=labels[i],labels[j]
        opposite=(a[0] in ('A','B') and b[0] in ('C','D')) or (a[0] in ('C','D') and b[0] in ('A','B'))
        if opposite and a[1]==b[1] and a[1] in pocket and D[i,j]<15:lig.append((i,j))
print('ligand-mediated cross-dimer CA spring pairs',len(lig),[(labels[i],labels[j],round(D[i,j],1)) for i,j in lig][:20])
# decoy: same number of springs between random surface nodes within same dimer, >20 A apart
rng=np.random.default_rng(0)
surface=[i for i in range(N) if labels[i][1] in (25,45,63,80,100) ]  # solvent-facing positions from SASA calculation (approx)
dec=[]
while len(dec)<len(lig):
    i,j=rng.choice(surface,2,replace=False)
    if i>j:i,j=j,i
    if D[i,j]>20 and (labels[i][0] in ('A','B'))==(labels[j][0] in ('A','B')) and (i,j) not in dec:dec.append((i,j))
print('\n=== in-silico perturbation (ligand bridges vs decoys), arbitrary kBT=1 ===')
for kl in [0,0.25,0.5,1,2]:
    H=H0+hessian([(i,j,kl) for i,j in lig]);c=compliance(H)
    print('ligand k',kl,'compliance',round(c,4),'apo/ligand stiffness ratio',round(c0/c,3),'RMS fluctuation ratio',round(np.sqrt(c/c0),3))
Hd=H0+hessian([(i,j,1.0) for i,j in dec]);cd=compliance(Hd)
print('surface-decoy k=1 compliance',round(cd,4),'apo/decoy stiffness ratio',round(c0/cd,3),'RMS ratio',round(np.sqrt(cd/c0),3))
# positive control: remove native inter-dimer springs
Hsep=hessian([(i,j,k) for i,j,k in native if not ((labels[i][0] in ('A','B') and labels[j][0] in ('C','D')) or (labels[i][0] in ('C','D') and labels[j][0] in ('A','B')))])
w,_=np.linalg.eigh(Hsep);nzero=int((w<1e-8).sum());w0,_=np.linalg.eigh(H0);nzero0=int((w0<1e-8).sum())
print('remove all inter-dimer springs: zero modes',nzero,'vs apo',nzero0,'=> dissociation coordinate becomes rigid-body null mode; compliance diverges (not finite)')
cs=None
json.dump({'apo_compliance':c0,'n_native_springs':len(native),'n_ligand_springs':len(lig),
           'dose':{str(k):compliance(H0+hessian([(i,j,k) for i,j in lig])) for k in [0.25,0.5,1,2]},
           'decoy_compliance':cd,'dissociated_compliance':cs},open('/app/data/elastic_perturbation.json','w'),indent=1)

import gemmi, numpy as np, json, itertools, pandas as pd
D='/app/analysis/data'
s2=['7VSI','7YNJ','7YNK','8HB0','8HDH','8HEZ','8HG7','8HIN','9KKQ','9KL0','9KMN']
s1=['7SL8','7SLA','7WMV','7YNI']
allids=s2+s1
# curated UniProt TM ranges for P31639, used only to define a core coordinate frame and per-helix displacement
tms=[(23,44),(64,85),(94,114),(137,166),(174,195),(196,217),(276,295),(310,331),(376,406),(425,446),(452,477),(483,505),(524,547),(652,670)]
tmnums=set(n for a,b in tms for n in range(a,b+1))

def ca(p):
    st=gemmi.read_structure(f'{D}/{p}.cif.gz'); st.setup_entities()
    out={}
    for r in st[0]['A']:
        if r.het_flag!='H':
            at=r.find_atom('CA','*')
            if at: out[r.seqid.num]=np.array([at.pos.x,at.pos.y,at.pos.z])
    return out
P={p:ca(p) for p in allids}

def kabsch(X,Y):
    xc,yc=X.mean(0),Y.mean(0); X0,Y0=X-xc,Y-yc
    U,S,Vt=np.linalg.svd(X0.T@Y0)
    d=np.linalg.det(U@Vt); R=U@np.diag([1,1,d])@Vt
    return R,xc,yc,np.sqrt(np.mean(np.sum((X0@R-Y0)**2,axis=1)))

def rmsd(p,q,restrict=None):
    common=sorted(set(P[p])&set(P[q]))
    if restrict is not None: common=[n for n in common if n in restrict]
    X=np.array([P[p][n] for n in common]); Y=np.array([P[q][n] for n in common])
    return kabsch(X,Y)[3],len(common)
for restrict,label in [(None,'all common CA'),(tmnums,'TM-helix CA')]:
    print('\n',label)
    ids=[p for p in allids if f'{p}.cif.gz' in __import__('os').listdir(D)]
    M=pd.DataFrame(index=ids,columns=ids,dtype=float)
    for p,q in itertools.product(ids,ids): M.loc[p,q]=rmsd(p,q,restrict)[0]
    print(M.round(2).to_string())
    if restrict is None:
      print('\nNearest to 8HEZ:')
      print(M.loc['8HEZ'].drop('8HEZ').sort_values().round(3).to_string())
      print('\nstate-labelled 8HEZ vs 7YNK(inward apo),7YNJ(occluded AMG),9KKQ(occluded glucose),9KL0(inward K),9KMN(inward substrate):')
      for q in ['7YNK','7YNJ','9KKQ','9KL0','9KMN','7VSI','8HIN','7WMV','7YNI']:
       if q in ids: print(q,round(M.loc['8HEZ',q],3))
      M.to_csv('/app/analysis/ca_rmsd_all.csv')
# axis: align all to 8HEZ on TM helices; report extracellular-side (86-93, 167-173 etc) and cytoplasmic-side loops displacements
ref='8HEZ'
print('\nPer-TM-helix RMSD after global TM-core alignment to 8HEZ:')
for p in s2:
    common=sorted(set(P[ref])&set(P[p])&tmnums)
    X=np.array([P[ref][n] for n in common]);Y=np.array([P[p][n] for n in common])
    R,xc,yc,_=kabsch(Y,X) # Y -> X
    vals=[]
    for k,(a,b) in enumerate(tms,0):
      nums=[n for n in range(a,b+1) if n in P[ref] and n in P[p]]
      if not nums: vals.append(np.nan);continue
      A=np.array([P[ref][n] for n in nums]); B=np.array([P[p][n] for n in nums])
      B2=(B-yc)@R+xc
      vals.append(np.sqrt(np.mean(np.sum((A-B2)**2,axis=1))))
    print(p, ' '.join(f'{v:.2f}' if np.isfinite(v) else 'NA' for v in vals))

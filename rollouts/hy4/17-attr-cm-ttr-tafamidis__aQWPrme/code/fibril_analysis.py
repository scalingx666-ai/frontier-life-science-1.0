import gemmi, json, numpy as np, collections, math, os
CIF='/app/data/cif'
fibril=['6SDZ','8E7D','8E7E','8E7H','8E7I','8E7J','8G9R','8GBR','8TDN','8TDO','8ADE','9NNN','7OB4','8PKE','8PKF','8PKG']
UNIPROT='MASHRLLLLCLAGLVFVSEAGPTGTGESKCPLMVKVLDAVRGSPAINVAVHVFRKAADDTWEPFASGKTSESGELHGLTTEEEFVEGIYKVEIDTKSYWKALGISPFHEHAEVVFTANDSGPRRYTIAALLSPYSYSTTAVVTNPKE'
MATURE=UNIPROT[20:]
AA1={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
def seq_of(c):return ''.join(AA1.get(r.name,'X') for r in c if r.entity_type==gemmi.EntityType.Polymer)
def offset(pdb,model):
    out={}
    for c in model:
        s=seq_of(c); frag=s[:min(30,len(s))]
        scores=[(sum(a!=b for a,b in zip(UNIPROT[k:k+len(frag)],frag)),k) for k in range(len(UNIPROT)-len(frag)+1)]
        d,pos=min(scores)
        if d>2: continue
        first=next((r.seqid.num for r in c if r.entity_type==gemmi.EntityType.Polymer),None)
        for r in c:
            if r.entity_type==gemmi.EntityType.Polymer and r.find_atom('CA','*'):
                full=pos+1+(r.seqid.num-first); out[(c.name,r.seqid.num)]=full-20
    return out
def values(b,tag): return [x for x in b.find_values(tag) if x not in ('?','.','')]
def one(b,tag): 
    v=values(b,tag); return v[0] if v else None

print('=== heart-derived TTR fibril coordinate deposits: provenance and sequence ===')
meta={}
for pdb in fibril:
    b=gemmi.cif.read_file(f'{CIF}/{pdb}.cif').sole_block(); st=gemmi.read_structure(f'{CIF}/{pdb}.cif'); m=st[0]
    off=offset(pdb,m); seq=one(b,'_entity_poly.pdbx_seq_one_letter_code_can'); seq=seq.replace('\n','') if seq else ''
    # align entity sequence to UniProt full-length and report differences in mature region
    pos=UNIPROT.find(seq[:30]) if seq else -1
    diffs=[]
    if pos>=0:
        for i,(a,bb) in enumerate(zip(seq,UNIPROT[pos:pos+len(seq)])):
            if a!=bb and pos+i+1-20>=1: diffs.append(f'{bb}{pos+i+1-20}{a}')
    tissue=one(b,'_entity_src_nat.tissue'); organ=one(b,'_em_entity_assembly_naturalsource.organ'); nat=one(b,'_em_entity_assembly.details')
    rise=one(b,'_em_helical_entity.axial_rise_per_subunit'); rot=one(b,'_em_helical_entity.angular_rotation_per_subunit'); sym=one(b,'_em_experiment.reconstruction_method')
    res=one(b,'_em_3d_reconstruction.resolution'); parts=one(b,'_em_3d_reconstruction.num_particles')
    chains=[c.name for c in m]; nchains=len(chains)
    meta[pdb]={'tissue':tissue,'organ':organ,'details':nat,'rise':float(rise) if rise else None,'rotation':float(rot) if rot else None,
               'reconstruction':sym,'resolution':float(res) if res else None,'particles':int(parts) if parts else None,
               'chains':nchains,'seq_len':len(seq),'variants':diffs,'method':one(b,'_exptl.method'),'uniprot_offset':pos}
    print(pdb,'method',meta[pdb]['method'],'res',res,'chains',nchains,'tissue',tissue,'organ',organ,'rise',rise,'rot',rot,'variants',diffs,
          'particles',parts,'details',str(nat)[:70])
json.dump(meta,open('/app/data/fibril_meta.json','w'),indent=1)
heart=[p for p,d in meta.items() if (d['tissue'] and d['tissue'].lower()=='heart') or (d['organ'] and d['organ'].lower()=='heart')]
wt=[p for p,d in meta.items() if not d['variants']]
print('\nheart-provenanced entries',len(heart),heart)
print('wild-type-sequence fibril entries',len(wt),wt)
print('variant-sequence fibril entries',[(p,d['variants']) for p,d in meta.items() if d['variants']])
print('helical rise values',[d['rise'] for d in meta.values() if d['rise']])

# cross-beta geometry on selected heart-derived wild-type and variant deposits
print('\n=== coordinate-derived cross-beta geometry ===')
def beta_phi_psi(model,off):
    beta=set(); tot=0
    for c in model:
        pol=[r for r in c if r.entity_type==gemmi.EntityType.Polymer]
        for i,r in enumerate(pol):
            prev=pol[i-1] if i>0 else None; nxt=pol[i+1] if i<len(pol)-1 else None
            vals=gemmi.calculate_phi_psi(prev,r,nxt)
            if not vals:continue
            phi,psi=vals[0],vals[1];tot+=1
            if -180<=phi<=-40 and 60<=psi<=180: beta.add((c.name,r.seqid.num))
    return beta,tot
def chain_centers(model):
    return {c.name:np.array([a.pos.tolist() for r in c if r.entity_type==gemmi.EntityType.Polymer for a in r if a.name=='CA']).mean(0) for c in model}
def hbonds_between(model):
    # backbone N--O distance < 3.5 A between adjacent layers (z-ordered chains); count interlayer H-bond candidates
    cen=chain_centers(model); order=sorted(cen,key=lambda c:cen[c][2])
    tot=0
    for a,b in zip(order,order[1:]):
        ca=next(c for c in model if c.name==a); cb=next(c for c in model if c.name==b)
        N=[];O=[]
        for r in ca:
            if r.entity_type==gemmi.EntityType.Polymer:
                x=r.find_atom('N','*'); 
                if x:N.append(x.pos.tolist())
        for r in cb:
            if r.entity_type==gemmi.EntityType.Polymer:
                x=r.find_atom('O','*')
                if x:O.append(x.pos.tolist())
        if N and O:
            d=np.linalg.norm(np.array(N)[:,None,:]-np.array(O)[None,:,:],axis=2)
            tot+=int((d<3.5).sum())
    return tot,order
geom={}
for pdb in fibril:
    st=gemmi.read_structure(f'{CIF}/{pdb}.cif');m=st[0]
    beta,tot=beta_phi_psi(m,None); hb,order=hbonds_between(m); cen=chain_centers(m)
    zs=[cen[c][2] for c in order]; dz=[round(zs[i+1]-zs[i],2) for i in range(len(zs)-1)]
    geom[pdb]={'beta_residues':len(beta),'total_residues':tot,'beta_fraction':len(beta)/tot if tot else None,
               'interlayer_backbone_NO_lt3.5':hb,'chain_order':order,'z_spacing':dz}
    print(pdb,'beta residues',len(beta),'/',tot,round(len(beta)/tot,3),'interlayer N-O<3.5',hb,'z spacings',dz)
json.dump(geom,open('/app/data/fibril_geom.json','w'),indent=1)

# native vs fibril fold comparison using contact-map overlap and Kabsch RMSD
print('\n=== native tetramer monomer vs patient fibril monomer ===')
ref=gemmi.make_assembly(gemmi.read_structure(f'{CIF}/1DVQ.cif').assemblies[0],gemmi.read_structure(f'{CIF}/1DVQ.cif')[0],gemmi.HowToNameCopiedChain.Short)
roff=offset('1DVQ',ref)
def ca_map(model,off):
    return {(c.name,off[(c.name,r.seqid.num)]):r.find_atom('CA','*').pos.tolist() for c in model for r in c
            if r.entity_type==gemmi.EntityType.Polymer and (c.name,r.seqid.num) in off and r.find_atom('CA','*')}
R=ca_map(ref,roff)
def contacts(M,cut=8):
    keys=sorted(M); P=np.array([M[k] for k in keys]); d=np.linalg.norm(P[:,None,:]-P[None,:,:],axis=2)
    return {(keys[i][1],keys[j][1]) for i in range(len(keys)) for j in range(i+4,len(keys)) if d[i,j]<cut}
Cref=contacts(R)
for pdb in ['8E7D','8E7H','8G9R','8GBR','8ADE','8E7E','8E7J','8PKE','8PKF','8PKG','6SDZ']:
    st=gemmi.read_structure(f'{CIF}/{pdb}.cif');m=st[0];off=offset(pdb,m)
    # middle chain with largest residue count
    c=max((c for c in m),key=lambda c:sum(1 for r in c if r.entity_type==gemmi.EntityType.Polymer))
    F=ca_map(gemmi.Model(),{}) if False else {(c.name,off[(c.name,r.seqid.num)]):r.find_atom('CA','*').pos.tolist() for r in c
        if r.entity_type==gemmi.EntityType.Polymer and (c.name,r.seqid.num) in off and r.find_atom('CA','*')}
    common=sorted(set(k[1] for k in F)&set(k[1] for k in R))
    Cf=contacts(F)
    overlap=len(Cref&Cf); jac=len(Cref&Cf)/len(Cref|Cf) if Cref|Cf else 0
    P=np.array([F[(c.name,k)] for k in common]);Q=np.array([R[(k0:=next(key for key in R if key[1]==k))]] if False else [R[next(key for key in R if key[1]==k)] for k in common])
    Pc=P-P.mean(0);Qc=Q-Q.mean(0);U,S,Vt=np.linalg.svd(Pc.T@Qc);d=np.sign(np.linalg.det(U@Vt));Rot=U@np.diag([1,1,d])@Vt
    rms=float(np.sqrt(((Pc@Rot-Qc)**2).sum()/len(P)))
    print(pdb,'chain',c.name,'common mature residues',len(common),'native contacts',len(Cref),'fibril contacts',len(Cf),
          'retained',overlap,'fraction native retained',round(overlap/len(Cref),3),'Jaccard',round(jac,3),'aligned CA RMSD',round(rms,2))

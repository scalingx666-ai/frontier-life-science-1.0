import gemmi, json, numpy as np, collections, math
CIF='/app/data/cif'
fibril=['6SDZ','8E7D','8E7E','8E7H','8E7I','8E7J','8G9R','8GBR','8TDN','8TDO','8ADE','9NNN','7OB4','8PKE','8PKF','8PKG']
UNIPROT='MASHRLLLLCLAGLVFVSEAGPTGTGESKCPLMVKVLDAVRGSPAINVAVHVFRKAADDTWEPFASGKTSESGELHGLTTEEEFVEGIYKVEIDTKSYWKALGISPFHEHAEVVFTANDSGPRRYTIAALLSPYSYSTTAVVTNPKE'
def values(b,tag): return [x for x in b.find_values(tag) if x not in ('?','.','')]
def one(b,tag):
    v=values(b,tag); return v[0] if v else None
def entity_info(pdb):
    b=gemmi.cif.read_file(f'{CIF}/{pdb}.cif').sole_block()
    raw=list(b.find_values('_entity_poly.pdbx_seq_one_letter_code_can'))[0]
    seq=gemmi.cif.as_string(raw).replace('\n','').replace(' ','')
    pos=UNIPROT.find(seq[:30])
    diffs=[]
    if pos>=0:
        for i,(a,bb) in enumerate(zip(seq,UNIPROT[pos:pos+len(seq)])):
            mature=pos+i+1-20
            if a!=bb and mature>=1: diffs.append(f'{bb}{mature}{a}')
    return b,seq,pos,diffs
def mature_map(pdb,st,offset=None):
    b,seq,pos,diffs=entity_info(pdb)
    out={}
    for c in st[0]:
        for r in c:
            if r.entity_type==gemmi.EntityType.Polymer and r.find_atom('CA','*') and r.label_seq:
                out[(c.name,r.seqid.num)]=pos+r.label_seq-20
    return out
print('=== heart-derived TTR fibril coordinate deposits: provenance and sequence ===')
meta={}
for pdb in fibril:
    b,seq,pos,diffs=entity_info(pdb);st=gemmi.read_structure(f'{CIF}/{pdb}.cif');m=st[0]
    tissue=one(b,'_entity_src_nat.tissue');organ=one(b,'_em_entity_assembly_naturalsource.organ');nat=one(b,'_em_entity_assembly.details')
    rise=one(b,'_em_helical_entity.axial_rise_per_subunit');rot=one(b,'_em_helical_entity.angular_rotation_per_subunit')
    res=one(b,'_em_3d_reconstruction.resolution');parts=one(b,'_em_3d_reconstruction.num_particles')
    meta[pdb]={'tissue':tissue,'organ':organ,'details':gemmi.cif.as_string(nat) if nat else None,
               'rise':float(rise) if rise else None,'rotation':float(rot) if rot else None,
               'resolution':float(res) if res else None,'particles':int(parts) if parts else None,
               'chains':len(m),'seq_len':len(seq),'variants':diffs,'method':one(b,'_exptl.method')}
    print(pdb,'res',res,'chains',len(m),'tissue',tissue,'organ',organ,'rise',rise,'rot',rot,
          'sequence variants vs UniProt',diffs,'particles',parts,'details',meta[pdb]['details'][:80] if meta[pdb]['details'] else '')
json.dump(meta,open('/app/data/fibril_meta2.json','w'),indent=1)
heart=[p for p,d in meta.items() if (d['tissue'] and d['tissue'].lower() in ('heart','cardiac')) or (d['organ'] and d['organ'].lower()=='heart')]
wt=[p for p,d in meta.items() if not d['variants']]
print('\nheart-provenanced',len(heart),heart)
print('wild-type-sequence',len(wt),wt)
print('variant-sequence',[(p,d['variants']) for p,d in meta.items() if d['variants']])
rise=[d['rise'] for d in meta.values() if d['rise']]
print('helical rise mean/min/max',np.mean(rise),min(rise),max(rise),'n',len(rise))

print('\n=== coordinate-derived cross-beta geometry ===')
def beta_phi_psi(model):
    beta=0;tot=0;angles=[]
    for c in model:
        pol=[r for r in c if r.entity_type==gemmi.EntityType.Polymer]
        for i,r in enumerate(pol):
            vals=gemmi.calculate_phi_psi(pol[i-1] if i>0 else None,r,pol[i+1] if i<len(pol)-1 else None)
            if not vals:continue
            phi,psi=np.degrees(vals[0]),np.degrees(vals[1]);tot+=1
            if -180<=phi<=-40 and 60<=psi<=180: beta+=1
    return beta,tot
def chain_centers(model):
    return {c.name:np.array([a.pos.tolist() for r in c if r.entity_type==gemmi.EntityType.Polymer for a in r if a.name=='CA']).mean(0) for c in model}
def hbonds_between(model):
    cen=chain_centers(model); order=sorted(cen,key=lambda c:cen[c][2]); tot=0
    for a,b in zip(order,order[1:]):
        ca=model[a];cb=model[b]
        N=[r.find_atom('N','*').pos.tolist() for r in ca if r.entity_type==gemmi.EntityType.Polymer and r.find_atom('N','*')]
        O=[r.find_atom('O','*').pos.tolist() for r in cb if r.entity_type==gemmi.EntityType.Polymer and r.find_atom('O','*')]
        if N and O: tot+=int((np.linalg.norm(np.array(N)[:,None,:]-np.array(O)[None,:,:],axis=2)<3.5).sum())
    return tot,order
geom={}
for pdb in fibril:
    st=gemmi.read_structure(f'{CIF}/{pdb}.cif');m=st[0]
    beta,tot=beta_phi_psi(m);hb,order=hbonds_between(m);cen=chain_centers(m)
    zs=[cen[c][2] for c in order];dz=[round(zs[i+1]-zs[i],2) for i in range(len(zs)-1)]
    dz=[x for x in dz if x>1]
    geom[pdb]={'beta_residues':beta,'total_residues':tot,'beta_fraction':beta/tot if tot else None,
               'interlayer_backbone_NO_lt3.5':hb,'z_spacing':dz,'mean_dz':float(np.mean(dz)) if dz else None}
    print(pdb,'beta',beta,'/',tot,round(beta/tot,3),'interlayer N-O<3.5',hb,'mean z spacing',round(np.mean(dz),2) if dz else None)
json.dump(geom,open('/app/data/fibril_geom2.json','w'),indent=1)
print('\nmean beta fraction',round(np.mean([d['beta_fraction'] for d in geom.values()]),3))

# native vs fibril fold
print('\n=== native tetramer monomer vs patient fibril monomer ===')
refst=gemmi.read_structure(f'{CIF}/1DVQ.cif');ref=gemmi.make_assembly(refst.assemblies[0],refst[0],gemmi.HowToNameCopiedChain.Short)
roff=mature_map('1DVQ',refst)
# map assembly chain names (A,B,C,D) from author chain names in deposited model (A,B); use first two chains for ref
def ca_map(model,off):
    return {(c.name,off[(c.name,r.seqid.num)]):r.find_atom('CA','*').pos.tolist() for c in model for r in c
            if r.entity_type==gemmi.EntityType.Polymer and (c.name,r.seqid.num) in off and r.find_atom('CA','*')}
# use deposited asymmetric unit for native reference (avoid assembly renaming)
R=ca_map(refst[0],roff)
def contacts(M,cut=8):
    keys=sorted(M);P=np.array([M[k] for k in keys]);d=np.linalg.norm(P[:,None,:]-P[None,:,:],axis=2)
    return {(keys[i][1],keys[j][1]) for i in range(len(keys)) for j in range(i+4,len(keys)) if d[i,j]<cut}
Cref=contacts(R)
print('native monomer CA pairs',len(R),'long-range contacts (<8 A)',len(Cref))
res=[]
for pdb in ['8E7D','8E7H','8G9R','8GBR','8ADE','8E7E','8E7J','9NNN','8PKE','8PKF','8PKG','6SDZ']:
    st=gemmi.read_structure(f'{CIF}/{pdb}.cif');m=st[0];off=mature_map(pdb,st)
    c=max(m,key=lambda c:sum(1 for r in c if r.entity_type==gemmi.EntityType.Polymer))
    F=ca_map(gemmi.Model(),{}) if False else {(c.name,off[(c.name,r.seqid.num)]):r.find_atom('CA','*').pos.tolist() for r in c
        if r.entity_type==gemmi.EntityType.Polymer and (c.name,r.seqid.num) in off and r.find_atom('CA','*')}
    common=sorted(set(k[1] for k in F)&set(k[1] for k in R))
    Cf=contacts(F);overlap=len(Cref&Cf);jac=len(Cref&Cf)/len(Cref|Cf) if Cref|Cf else 0
    P=np.array([F[(c.name,k)] for k in common]);Q=np.array([R[next(key for key in R if key[1]==k)] for k in common])
    Pc=P-P.mean(0);Qc=Q-Q.mean(0);U,S,Vt=np.linalg.svd(Pc.T@Qc);d=np.sign(np.linalg.det(U@Vt));Rot=U@np.diag([1,1,d])@Vt
    rms=float(np.sqrt(((Pc@Rot-Qc)**2).sum()/len(P)))
    res.append({'pdb':pdb,'common':len(common),'native_contacts':len(Cref),'fibril_contacts':len(Cf),'retained':overlap,'jaccard':jac,'rmsd':rms})
    print(pdb,'common',len(common),'fibril contacts',len(Cf),'native retained',overlap,'/',len(Cref),
          'frac',round(overlap/len(Cref),3),'Jaccard',round(jac,3),'CA RMSD',round(rms,2))
json.dump(res,open('/app/data/fibril_native_compare.json','w'),indent=1)

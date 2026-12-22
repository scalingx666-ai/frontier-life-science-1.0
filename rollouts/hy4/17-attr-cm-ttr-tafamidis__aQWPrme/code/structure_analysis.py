import gemmi, json, numpy as np, os, collections, gzip, xml.etree.ElementTree as ET
from scipy.stats import mannwhitneyu
CIF='/app/data/cif'
holo=json.load(open('/app/data/3MI_entries.json'))
apo=list(dict.fromkeys(json.load(open('/app/data/apo_ttr_entries.json'))))
UNIPROT='MASHRLLLLCLAGLVFVSEAGPTGTGESKCPLMVKVLDAVRGSPAINVAVHVFRKAADDTWEPFASGKTSESGELHGLTTEEEFVEGIYKVEIDTKSYWKALGISPFHEHAEVVFTANDSGPRRYTIAALLSPYSYSTTAVVTNPKE'
MATURE=UNIPROT[20:]
AA3to1=gemmi.find_tabulated_residue('ALA').one_letter_code.upper(),

def read_assembly(pdb):
    st=gemmi.read_structure(f'{CIF}/{pdb}.cif')
    if not st.assemblies: return st,None,None
    m=gemmi.make_assembly(st.assemblies[0],st[0],gemmi.HowToNameCopiedChain.Short)
    return st,m,st.cell

def polymer_residues(chains):
    return [(c.name,r) for c in chains for r in c if r.entity_type==gemmi.EntityType.Polymer and r.name in gemmi.RESIDUE_NAMES_1] if False else [(c.name,r) for c in chains for r in c if r.entity_type==gemmi.EntityType.Polymer]

def seq_from_chain(chain):
    return ''.join(gemmi.find_tabulated_residue(r.name).one_letter_code.upper() for r in chain if r.entity_type==gemmi.EntityType.Polymer)

def offset_map(model):
    # maps (chain, auth_seqid) -> mature residue number (1..127) using sequence alignment to UniProt mature TTR
    maps={}
    for c in model:
        s=seq_from_chain(c)
        pos=MATURE.find(s[:min(len(s),30)])
        if pos<0:
            # allow one mismatch: best offset by hamming distance
            scores=[(sum(a!=b for a,b in zip(MATURE[k:k+min(len(s),30)],s[:min(len(s),30)])),k) for k in range(len(MATURE)-30)]
            d,pos=min(scores)
            if d>2: continue
        first=next((r.seqid.num for r in c if r.entity_type==gemmi.EntityType.Polymer),None)
        if first is None: continue
        for r in c:
            if r.entity_type==gemmi.EntityType.Polymer and r.find_atom('CA','*'):
                maps[(c.name,r.seqid.num)]=pos+1+(r.seqid.num-first)
    return maps

def atoms_of(residue):
    return [(a.name,a.element.name,a.pos.tolist(),a.b_iso,a.occ) for a in residue]

def chain_coords(model):
    out={}
    for c in model:
        arr=[]
        for r in c:
            if r.entity_type==gemmi.EntityType.Polymer:
                for a in r:
                    if a.element.name not in ('H','D'): arr.append((r.seqid.num,a.name,a.element.name,a.pos.tolist(),a.b_iso))
        out[c.name]=arr
    return out

def contact_matrix(model,cut=4.5):
    cc=chain_coords(model); names=[c.name for c in model if c.name in cc]
    mat={}
    for i,n1 in enumerate(names):
        for n2 in names[i+1:]:
            a=np.array([x[3] for x in cc[n1]]); b=np.array([x[3] for x in cc[n2]])
            # chunk to limit memory
            cnt=0
            for k in range(0,len(a),500):
                d=np.linalg.norm(a[k:k+500,None,:]-b[None,:,:],axis=2)
                cnt+=int((d<cut).sum())
            mat[(n1,n2)]=cnt
    return mat

def ligand_contacts(model,cut=4.5):
    ligs=[(c.name,r) for c in model for r in c if r.name=='3MI']
    pro=chain_coords(model)
    out=[]
    for lc,lr in ligs:
        la=np.array([a.pos.tolist() for a in lr if a.element.name not in ('H','D')])
        lnames=[a.name for a in lr if a.element.name not in ('H','D')]
        lelems=[a.element.name for a in lr if a.element.name not in ('H','D')]
        perchain=collections.Counter(); residues=collections.Counter(); hbonds=[]; halogens=[]
        for cn,arr in pro.items():
            pa=np.array([x[3] for x in arr]); pn=np.array([x[1] for x in arr]); pe=np.array([x[2] for x in arr]); pres=np.array([x[0] for x in arr])
            d=np.linalg.norm(la[:,None,:]-pa[None,:,:],axis=2)
            idx=np.argwhere(d<cut)
            perchain[cn]=len(idx)
            for i,j in idx:
                residues[(cn,int(pres[j]))]+=1
                if lelems[i] in ('O','N') and pe[j] in ('O','N') and d[i,j]<3.5:
                    hbonds.append((cn,int(pres[j]),lnames[i],pn[j],round(float(d[i,j]),2)))
                if lelems[i]=='CL' and pe[j] in ('O','N') and d[i,j]<4.0:
                    halogens.append((cn,int(pres[j]),lnames[i],pn[j],round(float(d[i,j]),2)))
        out.append({'chain':lc,'seqid':lr.seqid.num,'natoms':len(la),'contacts':int(sum(perchain.values())),
                    'perchain':dict(perchain),'residues':{f'{k[0]}:{k[1]}':v for k,v in residues.items()},
                    'hbonds':hbonds,'halogens':halogens,'meanB':float(np.mean([a.b_iso for a in lr]))})
    return out

def rmsd_to_reference(model,ref,offset,ref_offset):
    # align C-alpha coordinates by mature residue number; tetramer-level superposition on all matched pairs
    def ca(model,off):
        d={}
        for c in model:
            for r in c:
                if r.entity_type==gemmi.EntityType.Polymer:
                    key=(c.name,r.seqid.num); a=r.find_atom('CA','*')
                    if a and key in off: d[(c.name,off[key])]=a.pos.tolist()
        return d
    A=ca(model,offset); B=ca(ref,ref_offset)
    # map chain names order-independent using best assignment of chain names (identity permutation checked)
    common=sorted(set(k[1] for k in A)&set(k[1] for k in B))
    # use chain A1 from ref and first model chain, monomer alignment to avoid symmetry ambiguity
    ch=next(iter(dict.fromkeys(k[0] for k in A))); rch=next(iter(dict.fromkeys(k[0] for k in B)))
    keys=[m for m in common if (ch,m) in A and (rch,m) in B]
    P=np.array([A[(ch,m)] for m in keys]); Q=np.array([B[(rch,m)] for m in keys])
    Pc=P-P.mean(0); Qc=Q-Q.mean(0)
    U,S,Vt=np.linalg.svd(Pc.T@Qc); d=np.sign(np.linalg.det(U@Vt)); D=np.diag([1,1,d]); R=U@D@Vt
    return float(np.sqrt(((Pc@R-Qc)**2).sum()/len(P))),len(keys)

# --- run ---
ref_st,ref,ref_cell=read_assembly('1DVQ')
ref_off=offset_map(ref)
print('=== native tetramer 1DVQ ===')
print('assembly chains',[c.name for c in ref],'resolution',ref_st.info['_refine.ls_d_res_high'][0] if '_refine.ls_d_res_high' in ref_st.info else 'n/a')
print('chain sequences',[(c.name,seq_from_chain(c)[:15],len(seq_from_chain(c))) for c in ref])
print('contact matrix (<4.5 A heavy atom pairs):',contact_matrix(ref))
print('mature-residue mapping span',min(ref_off.values()),max(ref_off.values()),'n',len(ref_off))

allholo={}
for pdb in holo:
    st,m,cell=read_assembly(pdb)
    if m is None: print(pdb,'no assembly');continue
    off=offset_map(m)
    lc=ligand_contacts(m)
    allholo[pdb]={'ligands':lc,'off':{f'{k[0]}:{k[1]}':v for k,v in off.items()},'contacts':{f'{k[0]}-{k[1]}':v for k,v in contact_matrix(m).items()},
                  'rmsd':rmsd_to_reference(m,ref,off,ref_off),'nchains':len([c for c in m]),
                  'resolution':float(st.info['_refine.ls_d_res_high'][0]) if '_refine.ls_d_res_high' in st.info else None}
    print('\n=== HOLO',pdb,'===')
    print('chains',[c.name for c in m],'resolution',allholo[pdb]['resolution'],'RMSD monomer to 1DVQ',allholo[pdb]['rmsd'])
    print('chain contact matrix',{k:v for k,v in contact_matrix(m).items() if v>0})
    for l in lc:
        print(' ligand',l['chain'],l['seqid'],'heavy atoms',l['natoms'],'contacts',l['contacts'],'by chain',l['perchain'],'meanB',round(l['meanB'],2))
        print('  residues',sorted(l['residues'].items(),key=lambda x:-x[1])[:20])
        print('  H-bonds',l['hbonds'],'halogen contacts',l['halogens'])

# consensus pocket residues in mature numbering
pocket=collections.Counter()
for pdb,d in allholo.items():
    for l in d['ligands']:
        for k,v in l['residues'].items():
            cn,sn=k.split(':'); key=d['off'].get(k)
            if key: pocket[key]+=1
print('\n=== consensus ligand-contact mature residues (>=4 holo structures) ===')
cons=[k for k,v in pocket.items() if v>=4]
print(sorted(cons),'counts',{k:pocket[k] for k in sorted(cons)})
json.dump({'holo':allholo,'pocket':dict(pocket),'consensus':cons,'ref_off':{f'{k[0]}:{k[1]}':v for k,v in ref_off.items()}},open('/app/data/structure_holo.json','w'),indent=1)

# B-factor analysis: normalized B at pocket vs non-pocket, holo vs apo
def bdata(pdb,pocket):
    st=gemmi.read_structure(f'{CIF}/{pdb}.cif')
    try: res=float(st.info['_refine.ls_d_res_high'][0])
    except: res=None
    off=offset_map(st[0])
    vals=[]
    for c in st[0]:
        for r in c:
            if r.entity_type==gemmi.EntityType.Polymer:
                a=r.find_atom('CA','*')
                if a and (c.name,r.seqid.num) in off:
                    vals.append((off[(c.name,r.seqid.num)],a.b_iso))
    if not vals: return None
    med=np.median([v[1] for v in vals])
    pk=[v[1]/med for v in vals if v[0] in pocket]
    rest=[v[1]/med for v in vals if v[0] not in pocket]
    return {'pdb':pdb,'res':res,'medianB':float(med),'pocket':float(np.mean(pk)) if pk else None,'rest':float(np.mean(rest)) if rest else None,
            'npocket':len(pk),'nrest':len(rest),'all':[v[1]/med for v in vals]}
bap=[bdata(p,pocket) for p in apo]; bho=[bdata(p,pocket) for p in holo]
bap=[x for x in bap if x and x['pocket'] and x['res']]; bho=[x for x in bho if x and x['pocket'] and x['res']]
print('\n=== B-factor controls ===')
print('apo n',len(bap),'resolution range',min(x['res'] for x in bap),max(x['res'] for x in bap))
print('holo n',len(bho),'resolution range',min(x['res'] for x in bho),max(x['res'] for x in bho))
for name,arr in [('apo',bap),('holo',bho)]:
    print(name,'mean normalized pocket B',round(np.mean([x['pocket'] for x in arr]),3),'mean rest',round(np.mean([x['rest'] for x in arr]),3),'median ratio pocket/rest',round(np.median([x['pocket']/x['rest'] for x in arr]),3))
# matched resolution subset apo <= max holo resolution
mx=max(x['res'] for x in bho); sub=[x for x in bap if x['res']<=mx]
print('resolution-matched apo subset n',len(sub),'mean pocket',round(np.mean([x['pocket'] for x in sub]),3),'median ratio',round(np.median([x['pocket']/x['rest'] for x in sub]),3))
print('MWU holo vs matched apo pocket/rest',mannwhitneyu([x['pocket']/x['rest'] for x in bho],[x['pocket']/x['rest'] for x in sub],alternative='less'))
# linear model: ratio ~ holo + resolution
import statsmodels.formula.api as smf, pandas as pd
df=pd.DataFrame([{'pdb':x['pdb'],'ratio':x['pocket']/x['rest'],'holo':1,'res':x['res']} for x in bho]+[{'pdb':x['pdb'],'ratio':x['pocket']/x['rest'],'holo':0,'res':x['res']} for x in sub])
fit=smf.ols('ratio ~ holo + res',data=df).fit()
print(fit.summary().tables[1])
json.dump({'apo':bap,'holo':bho,'matched_apo':[x['pdb'] for x in sub]},open('/app/data/bfactor.json','w'),indent=1)

# validation density support
print('\n=== ligand electron-density validation ===')
vres=[]
for pdb in holo:
    fn=f'{CIF}/{pdb}_validation.xml.gz'
    if not os.path.exists(fn): continue
    r=ET.parse(gzip.open(fn)).getroot()
    lig=[]; prot=[]
    for e in r.iter('ModelledSubgroup'):
        a=e.attrib
        if 'rscc' not in a: continue
        (lig if a.get('resname')=='3MI' else prot).append(float(a['rscc']))
    if lig:
        vres.append({'pdb':pdb,'lig_rscc':lig,'protein_median_rscc':float(np.median(prot)),'protein_n':len(prot)})
        print(pdb,'ligand RSCC',lig,'protein median',round(np.median(prot),3),'n protein',len(prot))
print('all ligand RSCC mean',round(np.mean([x for v in vres for x in v['lig_rscc']]),4),'n',sum(len(v['lig_rscc']) for v in vres))
json.dump(vres,open('/app/data/validation_rscc.json','w'),indent=1)

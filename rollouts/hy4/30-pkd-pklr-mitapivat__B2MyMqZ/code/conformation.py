"""Coordinate-only analysis of PKLR oligomeric state, pocket geometry and active-site geometry."""
import json, numpy as np, gemmi, collections
from struct_utils import structure_context
D='/app/data/cif'
UNIPROT=json.load(open('/app/data/P30613.json'))
BS=sorted({p for f in UNIPROT['features'] if f['type']=='Binding site'
           for p in range(f['location']['start']['value'],f['location']['end']['value']+1)})
POCKET={69,70,73,354,357,358,361,396,397,431,432,433,434,436,437,440,398}
FBP_SITE={474,475,476,477,478,479,480,525,532,556,557,558,559,560,561,562,563,564,565}
CORE=list(range(250,390))+list(range(47,116))
ACT=[p for p in BS if p<400]
PDBS=['14CK','14CL','14CM','14CN','8XFD','2VGB','6NN4','9R3I','9RDF','9VXP','9W4Q','9W7Y','9W81','9WDO','9WDQ','9WDR','9WDT','9WEZ']

def load(p):
    c=structure_context(f'{D}/{p}.cif'); st=c['structure'][0]
    chains={}
    for ch in st:
        ca={}; heavy=collections.defaultdict(list)
        for r in ch:
            if r.entity_type!=gemmi.EntityType.Polymer: continue
            rn=c['refnum'](ch.name,r.seqid.num)
            if rn is None: continue
            rn=int(rn)
            for a in r:
                if a.element.name in ('H','D'): continue
                heavy[rn].append(np.array(a.pos.tolist()))
                if a.name=='CA': ca[rn]=np.array(a.pos.tolist())
        chains[ch.name]={'ca':ca,'heavy':heavy}
    ligands=[(ch.name,r.name) for ch in st for r in ch if r.entity_type!=gemmi.EntityType.Polymer and r.name!='HOH']
    return {'pdb':p,'chains':chains,'ligands':ligands,'wv2':[x for x in ligands if x[1]=='WV2']}

data={p:load(p) for p in PDBS}
def contacts(d,ch1,ch2,cut=4.5):
    a,b=d['chains'][ch1]['heavy'],d['chains'][ch2]['heavy']
    common=set(a)&set(b)
    n=0
    for r in common:
        # grid-free brute force on 10-20 atoms per residue
        for x in a[r]:
            for y in b[r] if False else []: pass
    # use neighbour residue pairs within 12 A C-alpha to restrict
    ca1,ca2=d['chains'][ch1]['ca'],d['chains'][ch2]['ca']
    pairs=[(r1,r2) for r1 in ca1 for r2 in ca2 if np.linalg.norm(ca1[r1]-ca2[r2])<12]
    for r1,r2 in pairs:
        for x in d['chains'][ch1]['heavy'][r1]:
            for y in d['chains'][ch2]['heavy'][r2]:
                if np.linalg.norm(x-y)<cut: n+=1
    return n

def kabsch(P,Q):
    # superimpose P onto Q
    pc,qc=P.mean(0),Q.mean(0)
    H=(P-pc).T@(Q-qc); U,S,Vt=np.linalg.svd(H)
    d=np.sign(np.linalg.det(Vt.T@U.T)); Dmat=np.diag([1,1,d])
    R=Vt.T@Dmat@U.T
    return R, qc-R@pc

def rmsd_after_core(d,ch,ref,residues):
    a,b=d['chains'][ch]['ca'],ref['chains']['A']['ca']
    common=[r for r in CORE if r in a and r in b]
    if len(common)<50: return None,len(common)
    P=np.array([a[r] for r in common]); Q=np.array([b[r] for r in common])
    R,t=kabsch(P,Q)
    sel=[r for r in residues if r in a and r in b]
    if not sel: return None,len(common)
    X=np.array([a[r] for r in sel]); Y=np.array([b[r] for r in sel])
    return float(np.sqrt(np.mean(np.sum((R@X.T).T+t-Y,axis=1)**2))),len(common)

ref=data['9WDO']
print('== assembly / pocket ordering / interface geometry ==')
rows=[]
for p,d in data.items():
    n_wv2=len(d['wv2'])
    pklr_chains=[c for c,v in d['chains'].items() if v['ca']]
    pocket_modeled=np.mean([sum(1 for r in POCKET if r in d['chains'][c]['ca']) for c in pklr_chains]) if pklr_chains else 0
    # chain pairs with substantial interface
    pairs=[]
    for i,c1 in enumerate(pklr_chains):
        for c2 in pklr_chains[i+1:]:
            n=contacts(d,c1,c2)
            if n>=20: pairs.append((c1,c2,n))
    # distances between symmetry-related pocket residues for interface pairs
    p396=[];p433=[]
    for c1,c2,n in pairs:
        a,b=d['chains'][c1]['ca'],d['chains'][c2]['ca']
        if 396 in a and 396 in b: p396.append(np.linalg.norm(a[396]-b[396]))
        if 433 in a and 433 in b: p433.append(np.linalg.norm(a[433]-b[433]))
    row={'pdb':p,'chains':len(pklr_chains),'n_wv2':n_wv2,'pocket_res_modeled':round(pocket_modeled,1),
         'interfaces':len(pairs),'interface_contacts':[x[2] for x in pairs],
         'd396':[round(x,1) for x in p396],'d433':[round(x,1) for x in p433]}
    rows.append(row)
    print(p,'chains',len(pklr_chains),'WV2',n_wv2,'pocket residues modeled/chain',round(pocket_modeled,1),
          'interfaces',[(x[0],x[1],x[2]) for x in pairs],
          '396-396',[round(x,1) for x in p396],'433-433',[round(x,1) for x in p433])

print('\n== cryo-EM R-isoform series: geometry relative to 9WDO chain A ==')
for p in ['9VXP','9W4Q','9W7Y','9W81','9WDO','9WDQ','9WDR','9WDT','9WEZ']:
    d=data[p]
    vals={}
    for name,res in [('core',CORE),('active',ACT),('fbp_site',FBP_SITE),('pocket',sorted(POCKET))]:
        r,n=rmsd_after_core(d,'A',ref,res); vals[name]=r
    print(p,'WV2',len(d['wv2']),'core-fit n',len([r for r in CORE if r in d['chains']['A']['ca']]),
          {k:(round(v,2) if v else None) for k,v in vals.items()})
json.dump({'assembly':rows},open('/app/data/conformation.json','w'),indent=1)

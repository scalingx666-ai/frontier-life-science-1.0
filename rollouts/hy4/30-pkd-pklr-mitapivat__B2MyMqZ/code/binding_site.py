"""Own coordinate-based analysis of mitapivat (WV2) binding in PKLR structures."""
import json, collections, itertools, numpy as np, gemmi
from struct_utils import structure_context, REF

ENTRIES = ['14CK','8XFD','9WDO','9WDQ','9WDR','9WDT']
CUTOFF = 4.5
UNIPROT = json.load(open('/app/data/P30613.json'))
BINDING_SITES = sorted({p for f in UNIPROT['features'] if f['type']=='Binding site'
                        for p in range(f['location']['start']['value'], f['location']['end']['value']+1)})

def heavy(res): return [a for a in res if a.element.name not in ('H','D')]

def contacts_for_entry(pdb):
    c = structure_context(f'/app/data/cif/{pdb}.cif')
    st = c['structure']; model = st[0]
    ligands = [(ch.name,r) for ch in model for r in ch if r.name=='WV2']
    polymers = [(ch.name,r) for ch in model for r in ch if r.entity_type==gemmi.EntityType.Polymer]
    others = [(ch.name,r) for ch in model for r in ch
              if r.entity_type != gemmi.EntityType.Polymer and r.name not in ('WV2','HOH')]
    out=[]
    for lch,lig in ligands:
        latoms=heavy(lig)
        cont=collections.defaultdict(lambda: 99.)
        for ch,res in polymers:
            rn=c['refnum'](ch,res.seqid.num)
            if rn is None: continue
            for a in heavy(res):
                for b in latoms:
                    d=a.pos.dist(b.pos)
                    if d < cont[(ch,int(rn),res.name)]: cont[(ch,int(rn),res.name)]=d
        near={k:round(v,2) for k,v in cont.items() if v<=CUTOFF}
        # other ligands distances
        other_d={}
        for ch,res in others:
            dmin=min(a.pos.dist(b.pos) for a in heavy(res) for b in latoms)
            other_d[f'{ch}:{res.name}:{res.seqid.num}']=round(dmin,2)
        # binding site distances
        bs={rn:round(min(v for k,v in cont.items() if k[1]==rn),2) for rn in BINDING_SITES
            if any(k[1]==rn for k in cont)}
        out.append({'pdb':pdb,'ligand_chain':lch,'ligand_seqid':lig.seqid.num,
                    'n_ligand_atoms':len(latoms),
                    'contacts':[{'chain':k[0],'ref':k[1],'res':k[2],'d':v} for k,v in sorted(near.items(),key=lambda x:x[1])],
                    'n_chains':len({k[0] for k in near}),
                    'other_ligand_min':other_d,
                    'binding_site_min':bs,
                    'mean_lig_B':round(float(np.mean([a.b_iso for a in latoms])),2),
                    'mean_pocket_B':round(float(np.mean([a.b_iso for ch,res in polymers for a in heavy(res)
                                                        if (ch,c['refnum'](ch,res.seqid.num),res.name) in near])),2)
                   if near else None})
    return out

all_contacts=[]
for p in ENTRIES:
    cs=contacts_for_entry(p)
    print('==',p,'WV2 instances',len(cs))
    for c in cs:
        print(' ligand chain',c['ligand_chain'],'atoms',c['n_ligand_atoms'],'protein residues <=4.5A',len(c['contacts']),
              'chains',c['n_chains'],'meanB ligand/pocket',c['mean_lig_B'],c['mean_pocket_B'])
        print('  residues:',[(x['ref'],x['res'],x['chain'],x['d']) for x in c['contacts']])
        print('  other ligands nearest:',sorted(c['other_ligand_min'].items(),key=lambda x:x[1])[:6])
        print('  binding-site distances:',c['binding_site_min'])
    all_contacts.extend(cs)
json.dump({'entries':ENTRIES,'cutoff':CUTOFF,'binding_sites':BINDING_SITES,'ligands':all_contacts},
          open('/app/data/contacts.json','w'),indent=1)

# consensus pocket across independent structures
cnt=collections.Counter(); mind={}
for c in all_contacts:
    for x in c['contacts']:
        cnt[x['ref']]+=1; mind[x['ref']]=min(mind.get(x['ref'],99),x['d'])
print('\n== consensus pocket (canonical P30613 numbering) ==')
print('residues in >=4/6 distinct PDB entries:',[(r,n,round(mind[r],2)) for r,n in cnt.most_common() if n>=4])
print('all residues:',[(r,n,round(mind[r],2)) for r,n in cnt.most_common()])
print('UniProt binding-site residues:',BINDING_SITES)
print('overlap pocket/binding sites:',sorted(set(cnt)&set(BINDING_SITES)))

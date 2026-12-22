"""Contact-residue comparison of WV2 pocket, other ligands, FBP and substrate analogues."""
import glob, os, json, collections, numpy as np, gemmi
from struct_utils import structure_context, REF
CUT=4.5
COMMON={'HOH','MG','K','MN','EDO','GOL','PEG','FLC','FBP','OXL','PEP','PGA','FLC','AFP','WV2','CL','NA','SO4','DMS','ACT','PO4'}
WV2_POCKET={69,70,73,354,357,358,361,396,397,431,432,433,434,436,437,440,398}
UNIPROT=json.load(open('/app/data/P30613.json'))
BS=sorted({p for f in UNIPROT['features'] if f['type']=='Binding site'
           for p in range(f['location']['start']['value'],f['location']['end']['value']+1)})

def contacts(path, comp, cutoff=CUT):
    c=structure_context(path); st=c['structure'][0]
    polys=[(ch.name,r,c['refnum'](ch.name,r.seqid.num)) for ch in st for r in ch if r.entity_type==gemmi.EntityType.Polymer]
    out=[]
    for ch in st:
        for r in ch:
            if r.name!=comp: continue
            la=[a for a in r if a.element.name not in ('H','D')]
            d=collections.defaultdict(lambda:99.)
            for ch2,res,rn in polys:
                if rn is None: continue
                for a in res:
                    if a.element.name in ('H','D'): continue
                    for b in la:
                        v=a.pos.dist(b.pos)
                        if v<d[int(rn)]: d[int(rn)]=v
            near={k:v for k,v in d.items() if v<=cutoff}
            out.append({'chain':ch.name,'seqid':r.seqid.num,'residues':sorted(near)})
    return out

print('== ligand site overlaps with WV2 consensus pocket (canonical numbering) ==')
summary=[]
for path in sorted(glob.glob('/app/data/cif/*.cif')):
    p=os.path.basename(path)[:-4]
    c=structure_context(path)
    hets=sorted({r.name for ch in c['structure'][0] for r in ch if r.entity_type!=gemmi.EntityType.Polymer})
    for comp in hets:
        if comp in COMMON and comp not in ('FBP','OXL','PEP','PGA','AFP'): continue
        cs=contacts(path,comp)
        unionset=set().union(*[set(x['residues']) for x in cs]) if cs else set()
        ov=unionset & WV2_POCKET
        bs=unionset & set(BS)
        jac=len(ov)/len(unionset|WV2_POCKET) if unionset else 0
        print(f'{p:5s} {comp:6s} n={len(cs):2d} contact residues={len(unionset):2d} WV2-pocket overlap={len(ov):2d} Jaccard={jac:.2f} binding-site overlap={len(bs):2d} residues={sorted(unionset)[:30]}')
        summary.append({'pdb':p,'comp':comp,'n':len(cs),'residues':sorted(unionset),'pocket_overlap':sorted(ov),'jaccard':jac,'binding_overlap':sorted(bs)})
json.dump(summary,open('/app/data/ligand_sites.json','w'),indent=1)

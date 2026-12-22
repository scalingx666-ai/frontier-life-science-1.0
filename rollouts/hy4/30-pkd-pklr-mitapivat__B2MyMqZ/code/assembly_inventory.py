import gemmi, glob, os, collections, json
from struct_utils import structure_context
rows=[]
for path in sorted(glob.glob('/app/data/cif/*.cif')):
    p=os.path.basename(path)[:-4]
    c=structure_context(path); st=c['structure']; model=st[0]
    chains=list(model)
    poly=[(ch.name,[r for r in ch if r.entity_type==gemmi.EntityType.Polymer]) for ch in chains]
    het=collections.Counter(r.name for ch in chains for r in ch if r.entity_type!=gemmi.EntityType.Polymer and r.name!='HOH')
    lig=[(ch.name,r.seqid.num) for ch in chains for r in ch if r.name=='WV2']
    rows.append({'pdb':p,'chains':[ch.name for ch in chains],'n_poly_res':[len(rs) for _,rs in poly],
                 'het':dict(het),'n_WV2':len(lig),'WV2':lig,
                 'entity_len':{k:len(v) for k,v in c['entities'].items()},
                 'identity':{k:v[1] for k,v in c['maps'].items()}})
    print(p, 'chains',len(chains),'poly',sum(len(rs) for _,rs in poly),'WV2',len(lig),'het',dict(het))
json.dump(rows,open('/app/data/assembly_inventory.json','w'),indent=1)

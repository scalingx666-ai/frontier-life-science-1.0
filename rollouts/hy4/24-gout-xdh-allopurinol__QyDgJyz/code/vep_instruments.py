import requests,json,pandas as pd,collections
x=pd.read_csv('/app/analysis/tables/urate_instruments_distance_clumped.tsv',sep='\t')
v=[f"{r.chromosome} {r.base_pair_location} {r.base_pair_location} {r.other_allele}/{r.effect_allele} 1" for _,r in x.iterrows()]
r=requests.post('https://grch37.rest.ensembl.org/vep/human/region',headers={'Content-Type':'application/json','Accept':'application/json'},data=json.dumps({'variants':v}),timeout=120)
print('status',r.status_code,'n',len(r.json()))
genes=[]; cons=[]
for q in r.json():
 gs=set(); cs=set()
 for c in q.get('transcript_consequences',[]):
  if c.get('gene_symbol'): gs.add(c['gene_symbol'])
  cs.update(c.get('consequence_terms',[]))
 genes.append(';'.join(sorted(gs))); cons.append(';'.join(sorted(cs)))
x['genes']=genes; x['consequences']=cons
x.to_csv('/app/analysis/tables/urate_instruments_vep.tsv',sep='\t',index=False)
c=collections.Counter(g for s in genes for g in s.split(';') if g)
print('top genes',c.most_common(30))
print('n instruments with any gene',sum(bool(g) for g in genes),'of',len(x))
print(x[['chromosome','base_pair_location','variant_id','genes','consequences']].head(20).to_string(index=False))

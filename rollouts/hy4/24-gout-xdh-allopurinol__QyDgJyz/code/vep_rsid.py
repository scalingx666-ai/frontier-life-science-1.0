import requests,json,pandas as pd,collections
x=pd.read_csv('/app/analysis/tables/urate_instruments_distance_clumped.tsv',sep='\t')
v=[f"{r.chromosome} {r.base_pair_location} {r.base_pair_location} {r.other_allele}/{r.effect_allele} 1" for _,r in x.iterrows()]
r=requests.post('https://grch37.rest.ensembl.org/vep/human/region',headers={'Content-Type':'application/json','Accept':'application/json'},data=json.dumps({'variants':v}),timeout=180)
print('status',r.status_code,'n',len(r.json()))
out=r.json()
open('/app/analysis/tables/urate_instruments_vep.json','w').write(json.dumps(out))
rows=[]
for q in out:
    ids=sorted({c['id'] for c in q.get('colocated_variants',[]) if c.get('id','').startswith('rs')})
    alleles=sorted({c.get('allele_string','') for c in q.get('colocated_variants',[]) if c.get('allele_string')})
    rows.append((q.get('input'),';'.join(ids),';'.join(alleles)))
t=pd.DataFrame(rows,columns=['input','rsid','allele_string'])
t.to_csv('/app/analysis/tables/urate_instruments_rsid.tsv',sep='\t',index=False)
print('with rsid',sum(t.rsid!=''),'of',len(t),'multi rsid',sum(t.rsid.str.contains(';')))
print(t.head(15).to_string(index=False))
g=pd.read_csv('/app/analysis/tables/urate_instruments_vep.tsv',sep='\t')
print('instruments with XDH gene annotation',g.genes.fillna('').str.contains('XDH').sum())
c=collections.Counter(gg for s in g.genes.fillna('') for gg in s.split(';') if gg)
print('XDH count',c['XDH'],'top genes',c.most_common(12))

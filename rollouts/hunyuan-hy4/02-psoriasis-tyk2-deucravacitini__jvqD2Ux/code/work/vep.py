import requests, json, time
variants=["19 10352442 10352442 G/C 1 rs34536443","19 10359299 10359299 A/C 1 rs12720356","19 10380329 10380329 C/G 1 rs2304257","19 10364976 10364976 C/A 1 rs2304256","19 10349293 10349293 G/A 1 rs35251378","19 10366391 10366391 A/G 1 rs34725611","19 10355447 10355447 C/T 1 rs11085727"]
url='https://rest.ensembl.org/vep/human/region'
r=requests.post(url,headers={'Content-Type':'application/json','Accept':'application/json'},data=json.dumps({'variants':variants}),timeout=120)
print('status',r.status_code)
out=r.json()
for x in out:
    if isinstance(x,dict):
        tc=x.get('transcript_consequences',[])
        c=[t for t in tc if t.get('gene_symbol')=='TYK2']
        print(x.get('input'),x.get('id'),x.get('most_severe_consequence'),[(t.get('protein_start'),t.get('amino_acids'),t.get('consequence_terms'),t.get('sift_prediction'),t.get('polyphen_score')) for t in c[:2]])
    else: print(x)
open('raw/vep_TYK2_variants.json','w').write(json.dumps(out))

import requests, json
c=json.load(open('/app/analysis/results/gene_coords.json')); out={}
for g,d in c.items():
    ch=d['seq_region_name']; s=d['start']; e=d['end']
    u=f'https://grch37.rest.ensembl.org/map/human/GRCh38/{ch}:{s}-{e}/GRCh37'
    r=requests.get(u,headers={'Content-Type':'application/json'},timeout=60)
    # GRCh38->GRCh37 mapping uses GRCh37 server with /map/human/GRCh38:...
    if r.ok and r.json().get('mappings'):
        m=r.json()['mappings'][0]['mapped']; out[g]={'seq_region_name':m['seq_region_name'],'start':m['start'],'end':m['end']}
        print(g,d['start'],d['end'],'->',out[g])
    else: print('FAIL',g,r.status_code,r.text[:150])
json.dump(out,open('/app/analysis/results/lift_coords.json','w'),indent=1)

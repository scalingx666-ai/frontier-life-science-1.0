import requests, json
genes=['CALCA','CALCB','CALCRL','RAMP1','RAMP2','RAMP3','CALCR','TRPA1','KCNK5','LRP1']
out={}
for g in genes:
    r=requests.get(f'https://rest.ensembl.org/lookup/symbol/homo_sapiens/{g}',headers={'Content-Type':'application/json'},timeout=60)
    if r.ok:
        d=r.json(); out[g]={k:d.get(k) for k in ['display_name','description','seq_region_name','start','end','strand','biotype','version']}
        print(g,out[g])
json.dump(out,open('/app/analysis/results/gene_coords.json','w'),indent=1)

import requests, collections, json
B='https://www.ebi.ac.uk/gwas/rest/api/v2/associations'
def get(**kw):
    kw.setdefault('size',500)
    r=requests.get(B,params=kw,timeout=120)
    if r.status_code!=200: print('ERR',r.status_code,kw,r.text[:200]); return []
    d=r.json(); print('query',kw,'total',d['page']['totalElements'])
    return d.get('_embedded',{}).get('associations',[])
mapt=get(mapped_gene='MAPT')
json.dump(mapt,open('/app/data/meta/gwas_mapt_associations.json','w'))
traits=collections.Counter(t['efo_trait'] for a in mapt for t in a['efo_traits'])
print('MAPT top EFO traits',traits.most_common(20))
print('MAPT pvalue min',min(a['p_value'] for a in mapt if a['p_value']),'n studies',len(set(a['accession_id'] for a in mapt)))
for trait in ['Alzheimer disease','progressive supranuclear palsy','Parkinson disease','frontotemporal dementia','corticobasal degeneration','tauopathy','Alzheimer disease biomarkers','cerebrospinal fluid tau']:
    z=get(mapped_gene='MAPT',efo_trait=trait)
    if z:
        print('COMBO MAPT +',trait,'n',len(z),'minp',min(a['p_value'] for a in z if a['p_value']),'studies',sorted(set(a['accession_id'] for a in z))[:10],'traits',[a['reported_trait'] for a in z[:5]])
for gene in ['APOE','TREM2','BIN1']:
    z=get(mapped_gene=gene,efo_trait='Alzheimer disease')
    if z: print('COMBO',gene,'+ Alzheimer disease n',len(z),'minp',min(a['p_value'] for a in z if a['p_value']))
z=get(mapped_gene='MAPT',efo_trait='Alzheimer disease')
for a in z: print('AD-MAPT ASSOC',a['accession_id'],a['locations'],a['mapped_genes'],a['snp_effect_allele'],a['p_value'],a['reported_trait'],[t['efo_trait'] for t in a['efo_traits']])
ad=get(efo_trait='Alzheimer disease',size=500)
adgenes=collections.Counter(g for a in ad for g in a['mapped_genes'])
print('AD first-page top genes',adgenes.most_common(15))

"""Rebuild human-genetic evidence for HAE from raw ClinVar records (E-utilities XML).

Writes: tables/clinvar_gene_counts.tsv, tables/clinvar_hae_variants.tsv,
        tables/clinvar_trait_counts.tsv, tables/clinvar_stats.tsv
"""
import os, re, time, json, math, itertools
import requests
import pandas as pd
import numpy as np
from scipy.stats import fisher_exact, binomtest
from statsmodels.stats.multitest import multipletests
from lxml import etree

ROOT='/app/analysis'; DATA=ROOT+'/data'; TAB=ROOT+'/tables'
os.makedirs(TAB,exist_ok=True)
E='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
S=requests.Session(); S.headers.update({'User-Agent':'codex-evidence-analysis/1.0'})

GENES=['SERPING1','F12','PLG','KNG1','ANGPT1','CPN1','MYOF','HS3ST6','DAB2IP','KLKB1',
       'F11','F2','F10','F9','F7','PROC','PRSS1','KLK1','C1S','C1R','SERPINA1','PLAT','PLAU',
       'BDKRB2','CMA1','ELANE','PRTN3','CTRB1']

def esearch(term,retmax=0):
    for attempt in range(4):
        r=S.get(E+'esearch.fcgi',params={'db':'clinvar','term':term,'retmax':retmax,'retmode':'text'},timeout=60)
        if r.status_code==200 and '<Count>' in r.text:
            return r.text
        time.sleep(1+attempt)
    raise RuntimeError('esearch failed: '+term+' '+r.text[:200])

def count(term): return int(re.search(r'<Count>(\d+)</Count>',esearch(term)).group(1))
def ids(term,retmax=10000):
    txt=esearch(term,retmax)
    return re.findall(r'<Id>(\d+)</Id>',txt)

# ---- gene-level counts and HAE-trait counts ----
rows=[]
for g in GENES:
    n=count(f'{g}[gene]'); hae=count(f'{g}[gene] AND "hereditary angioedema"[trait]')
    for trait in ['factor XI deficiency','factor XII deficiency disease','thrombophilia','bradykinin']:
        pass
    rows.append(dict(gene=g,variants=n,hae_trait_variants=hae))
    print(g,n,hae,flush=True)
    time.sleep(0.45)
df=pd.DataFrame(rows); df.to_csv(TAB+'/clinvar_gene_counts.tsv',sep='\t',index=False)

# ---- phenotype control counts ----
traits=['"hereditary angioedema type 1"[trait]','"hereditary angioedema type 2"[trait]',
        '"hereditary angioedema type 3"[trait]','"factor XI deficiency"[trait]',
        '"factor XII deficiency disease"[trait]','"prothrombin deficiency"[trait]',
        '"factor X deficiency"[trait]','"plasminogen deficiency"[trait]']
trows=[]
for g in GENES:
    for t in traits:
        c=count(f'{g}[gene] AND {t}')
        trows.append(dict(gene=g,trait=t,c=c))
        time.sleep(0.36)
tdf=pd.DataFrame(trows); tdf.to_csv(TAB+'/clinvar_trait_counts.tsv',sep='\t',index=False)

# ---- raw XML for all HAE-trait variants in HAE genes ----
HAEGENES=['SERPING1','F12','PLG','KNG1','ANGPT1','CPN1','MYOF','HS3ST6','C1S','SERPINA1','BDKRB2']
recs={}
for g in HAEGENES:
    idlist=ids(f'{g}[gene] AND "hereditary angioedema"[trait]')
    print('fetch',g,len(idlist),flush=True)
    for k in range(0,len(idlist),200):
        chunk=idlist[k:k+200]
        r=S.get(E+'efetch.fcgi',params={'db':'clinvar','id':','.join(chunk),'rettype':'vcv','is_variationid':'true'},timeout=180)
        if r.status_code!=200: print('fetch failure',g,k,r.status_code,flush=True); continue
        recs[(g,k)]=r.text
        time.sleep(0.4)
open(DATA+'/clinvar_hae_efetch.json','w').write(json.dumps({f'{g}:{k}':v for (g,k),v in recs.items()}))

def txt(el,path):
    v=el.xpath(path)
    return (v[0].strip() if v else '')

out=[]
for (g,k),raw in recs.items():
    root=etree.fromstring(raw.encode())
    for va in root.xpath('//VariationArchive'):
        d=dict(query_gene=g,variation_id=va.get('VariationID'),name=va.get('VariationName'),
               variation_type=va.get('VariationType'),accession=va.get('Accession'),
               n_submissions=va.get('NumberOfSubmissions'))
        d['genes']='|'.join(sorted(set(va.xpath('.//GeneList/Gene/@Symbol'))))
        d['protein_change']=txt(va,'.//SimpleAllele/ProteinChange/text()')
        d['variant_type']=txt(va,'.//SimpleAllele/VariantType/text()')
        d['classification']=txt(va,'./ClassifiedRecord/Classifications/GermlineClassification/Description/text()')
        d['review']=txt(va,'./ClassifiedRecord/Classifications/GermlineClassification/ReviewStatus/text()')
        d['hgvs_c']='|'.join(x for x in va.xpath('.//HGVSlist/HGVS[@Type="coding"]//Expression/text()') if 'c.' in x)[:300]
        d['traits']='|'.join(sorted(set(x.strip() for x in va.xpath('./ClassifiedRecord/Classifications/GermlineClassification/ConditionList/TraitSet/Trait/Name/ElementValue[@Type="Preferred"]/text()'))))
        d['medgen']='|'.join(sorted(set(va.xpath('./ClassifiedRecord/ClassifiedConditionList/ClassifiedCondition/@ID'))))
        out.append(d)
rdf=pd.DataFrame(out).drop_duplicates('variation_id')
rdf.to_csv(TAB+'/clinvar_hae_variants.tsv',sep='\t',index=False)
print('parsed HAE records',len(rdf),flush=True)

# ---- enrichment statistics: each gene vs all other genes in panel ----
N=df.variants.sum(); H=df.hae_trait_variants.sum()
stats=[]
for _,r in df.iterrows():
    a=int(r.hae_trait_variants); b=int(r.variants-a); c=int(H-a); d=int(N-H-r.variants+a)
    odd,p=fisher_exact([[a,b],[c,d]],alternative='greater')
    stats.append(dict(gene=r.gene,a=a,b=b,odds_ratio=odd,p=p,
                      frac=a/r.variants,background=(H-a)/(N-r.variants)))
sdf=pd.DataFrame(stats); sdf['q_bh']=multipletests(sdf.p,method='fdr_bh')[1]
sdf['q_bonf']=multipletests(sdf.p,method='bonferroni')[1]
sdf.to_csv(TAB+'/clinvar_stats.tsv',sep='\t',index=False)
print(sdf.sort_values('p').head(15).to_string(index=False),flush=True)

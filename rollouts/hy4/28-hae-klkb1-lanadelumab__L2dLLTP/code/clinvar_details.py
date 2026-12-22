"""Detailed ClinVar analysis: global enrichment, variant classes, F12 activation-loop clustering."""
import re,time,json,os
import numpy as np,pandas as pd,requests
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests
from lxml import etree
D='/app/analysis/data'; T='/app/analysis/tables'; E='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
S=requests.Session(); S.headers.update({'User-Agent':'codex-evidence-analysis/1.0'})
def esearch(term,retmax=0):
    for a in range(4):
        r=S.get(E+'esearch.fcgi',params={'db':'clinvar','term':term,'retmax':retmax,'retmode':'text'},timeout=60)
        if r.status_code==200 and '<Count>' in r.text: return r.text
        time.sleep(1+a)
    raise RuntimeError(term)
def count(t): return int(re.search(r'<Count>(\d+)</Count>',esearch(t)).group(1))
def ids(t,retmax=10000): return re.findall(r'<Id>(\d+)</Id>',esearch(t,retmax))
Nall=count('all[filter]'); Nhae=count('"hereditary angioedema"[trait]')
print('ClinVar total variants',Nall,'HAE-trait variants',Nhae,'background fraction',Nhae/Nall,flush=True)

df=pd.read_csv(T+'/clinvar_gene_counts.tsv',sep='\t')
rows=[]
for _,r in df.iterrows():
    a=int(r.hae_trait_variants); b=int(r.variants-a)
    odd,p=fisher_exact([[a,b],[Nhae-a,Nall-Nhae-a-b]],alternative='greater')
    rows.append(dict(gene=r.gene,variants=b+a,hae=a,frac=a/(a+b),odds_vs_all_ClinVar=odd,p=p))
x=pd.DataFrame(rows); x['q_bh']=multipletests(x.p,method='fdr_bh')[1]
x.to_csv(T+'/clinvar_global_enrichment.tsv',sep='\t',index=False)
print(x.sort_values('p').head(12).to_string(index=False,float_format=lambda v:f'{v:.4g}'),flush=True)

# ---- HAE variant details ----
v=pd.read_csv(T+'/clinvar_hae_variants.tsv',sep='\t')
def lof(row):
    n=str(row['name']); vt=str(row['variation_type']); pc=str(row['protein_change'])
    return bool(re.search(r'fs|Ter|\*|del|dup|ins|splice|c\.\d+[+-]\d',n+' '+pc,re.I)) or vt in ['Deletion','Duplication','Insertion','Indel']
v['predicted_LoF']=v.apply(lof,axis=1)
v['pathogenic']=v.classification.str.contains('Pathogenic',case=False,na=False)&~v.classification.str.contains('Benign|Uncertain|conflict',case=False,na=False)
print('\nHAE variant classes by gene:')
g=v.groupby('query_gene').agg(n=('variation_id','size'),pathogenic=('pathogenic','mean'),
    LoF=('predicted_LoF','mean'),reviewed=('review',lambda s:s.str.contains('multiple submitters|expert panel|practice guideline',case=False).mean()))
print(g.to_string(float_format=lambda z:f'{z:.3f}'),flush=True)
print('\nSERPING1 HAE top traits:'); print(v[v.query_gene=='SERPING1'].traits.value_counts().head(10).to_string())
print('\nF12 HAE top traits:'); print(v[v.query_gene=='F12'].traits.value_counts().head(10).to_string())
g.to_csv(T+'/clinvar_hae_variant_classes.tsv',sep='\t')

# ---- F12 all-variant protein positions ----
f12ids=ids('F12[gene]',retmax=10000); print('F12 ids',len(f12ids),flush=True)
raw=[]
for k in range(0,len(f12ids),200):
    r=S.get(E+'efetch.fcgi',params={'db':'clinvar','id':','.join(f12ids[k:k+200]),'rettype':'vcv','is_variationid':'true'},timeout=180)
    raw.append(r.text); time.sleep(0.4)
open(D+'/clinvar_f12_efetch.json','w').write(json.dumps(raw))
hae_ids=set(v[v.query_gene=='F12'].variation_id.astype(str))
recs=[]
for rawxml in raw:
    root=etree.fromstring(rawxml.encode())
    for va in root.xpath('//VariationArchive'):
        nm=va.get('VariationName',''); pc=va.xpath('.//SimpleAllele/ProteinChange/text()')
        tr='|'.join(x.strip() for x in va.xpath('.//TraitSet/Trait/Name/ElementValue[@Type="Preferred"]/text()'))
        cl=va.xpath('./ClassifiedRecord/Classifications/GermlineClassification/Description/text()')
        m=re.search(r'p\.[A-Za-z]{3}(\d+)',nm)
        pos=int(m.group(1)) if m else None
        recs.append(dict(variation_id=va.get('VariationID'),name=nm,position=pos,
                         is_hae=va.get('VariationID') in hae_ids,hae_trait='angioedema' in tr.lower(),traits=tr,
                         classification=cl[0].strip() if cl else '',variation_type=va.get('VariationType')))
f=pd.DataFrame(recs).drop_duplicates('variation_id'); f.to_csv(T+'/clinvar_f12_all_variants.tsv',sep='\t',index=False)
print('F12 records',len(f),'with protein position',f.position.notna().sum(),'HAE',f.is_hae.sum(),flush=True)
# activation-region enrichment (F12 disordered/activation region 298-359 from UniProt feature)
pos=f[f.position.notna()].copy(); pos['region']=pos.position.between(298,359)
a=int(((pos.region)&(pos.is_hae)).sum()); b=int(((~pos.region)&(pos.is_hae)).sum())
c=int(((pos.region)&(~pos.is_hae)).sum()); d=int(((~pos.region)&(~pos.is_hae)).sum())
odd,p=fisher_exact([[a,b],[c,d]],alternative='greater')
print('F12 activation region 298-359 contingency [[HAE,in],[HAE,out],[nonHAE,in],[nonHAE,out]]',a,b,c,d,'OR',odd,'p',p,flush=True)
haepos=pos[pos.is_hae]
print('F12 HAE protein changes (top):')
print(haepos.name.value_counts().head(25).to_string(),flush=True)
print('F12 HAE residue position counts:',haepos.position.value_counts().head(20).to_dict(),flush=True)
pd.DataFrame([dict(test='F12_HAE_variants_in_residues_298_359',a=a,b=b,c=c,d=d,odds_ratio=odd,p=p)]).to_csv(T+'/f12_region_enrichment.tsv',sep='\t',index=False)

# ---- phenotype control traits ----
tr=pd.read_csv(T+'/clinvar_trait_counts.tsv',sep='\t')
piv=tr.pivot(index='gene',columns='trait',values='c')
sel=['SERPING1','F12','F11','F2','F10','PLG','KLKB1','KNG1','ANGPT1','CPN1','PRSS1']
print('\nTrait counts:'); print(piv.loc[[s for s in sel if s in piv.index]].to_string(),flush=True)

"""Fetch region-level summary statistics from public tabix-indexed files."""
import pysam, csv, os, sys

OUT = '/app/analysis/tables'
os.makedirs(OUT, exist_ok=True)
REGION = ('16', 26200000, 28500000)
GWAS_BASE = 'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/'
EQTL_BASE = 'https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/'
sources = {
 'asthma_GBMI': GWAS_BASE + 'GCST90399001-GCST90400000/GCST90399686/harmonised/GCST90399686.h.tsv.gz',
 'asthma_MVP': GWAS_BASE + 'GCST90476001-GCST90477000/GCST90476024/harmonised/GCST90476024.h.tsv.gz',
 'eqtl_Th2': EQTL_BASE + 'QTS000026/QTD000454/QTD000454.all.tsv.gz',
 'eqtl_GTEx_blood': EQTL_BASE + 'QTS000015/QTD000356/QTD000356.all.tsv.gz',
 'eqtl_GTEx_lung': EQTL_BASE + 'QTS000015/QTD000271/QTD000271.all.tsv.gz',
 'eqtl_CD4_BLUEPRINT': EQTL_BASE + 'QTS000002/QTD000031/QTD000031.all.tsv.gz',
}
headers = {
 'asthma_GBMI': 'chromosome base_pair_location effect_allele other_allele beta standard_error effect_allele_frequency p_value rsid'.split(),
 'asthma_MVP': 'chromosome base_pair_location effect_allele other_allele odds_ratio standard_error effect_allele_frequency p_value rsid'.split(),
}
eqtl_header = 'molecular_trait_id chromosome position ref alt variant ma_samples maf pvalue beta se type ac an r2 molecular_trait_object_id gene_id median_tpm rsid'.split()
for k in sources:
    if k.startswith('eqtl'): headers[k]=eqtl_header

for name, url in sources.items():
    path = f'{OUT}/{name}.chr16.tsv'
    if os.path.exists(path) and os.path.getsize(path)>1000:
        print('cached', name); continue
    print('fetching', name, url, flush=True)
    tb = pysam.TabixFile(url)
    rows = list(tb.fetch(*REGION))
    with open(path,'w') as f:
        f.write('\t'.join(headers[name])+'\n')
        f.write('\n'.join(rows)+'\n')
    print(name, 'rows', len(rows), 'written', path, flush=True)

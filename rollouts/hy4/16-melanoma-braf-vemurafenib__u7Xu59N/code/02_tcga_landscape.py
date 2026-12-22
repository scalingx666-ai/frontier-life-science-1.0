"""TCGA-SKCM somatic mutation landscape + MAPK-output transcript signature.

Inputs: 472 open-access GDC 'aliquot ensemble masked' MAFs (raw somatic calls)
and cBioPortal mRNA-seq V2 RSEM values for selected genes (raw expression values).
"""
import glob, gzip, collections, json
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

MAF = sorted(glob.glob('/app/data/maf/*/*.maf.gz'))
cols = ['Hugo_Symbol','Chromosome','Start_Position','Reference_Allele','Tumor_Seq_Allele2',
        'Variant_Classification','Variant_Type','Tumor_Sample_Barcode','HGVSp_Short','HGVSc',
        't_alt_count','t_ref_count','Mutation_Status','Transcript_ID','gnomAD_AF','Existing_variation','Protein_position']
frames=[]
for f in MAF:
    d = pd.read_csv(f, sep='\t', comment='#', usecols=cols, dtype=str, low_memory=False)
    frames.append(d)
maf = pd.concat(frames, ignore_index=True)
maf['patient'] = maf.Tumor_Sample_Barcode.str[:12]
maf['alt'] = pd.to_numeric(maf.t_alt_count, errors='coerce')
maf['ref'] = pd.to_numeric(maf.t_ref_count, errors='coerce')
maf['vaf'] = maf.alt/(maf.alt+maf.ref)
print('MAF files', len(MAF), 'calls', len(maf), 'patients', maf.patient.nunique())
print('Variant classifications', maf.Variant_Classification.value_counts().head(8).to_dict())
nonsilent = ~maf.Variant_Classification.isin(['Silent','Intron','3\'UTR','5\'UTR','IGR','RNA','Splice_Region'])
ns = maf[nonsilent]
genes = ['BRAF','NRAS','KRAS','HRAS','KIT','NF1','MAP2K1','MAPK1','TP53','CDKN2A','PTEN']
for g in genes:
    sub = ns[ns.Hugo_Symbol == g]
    print('GENE', g, 'nonsilent calls', len(sub), 'patients', sub.patient.nunique())

braf = ns[ns.Hugo_Symbol == 'BRAF']
# GDC MAFs annotate BRAF on ENST00000288602 (806 aa): canonical P15056 V600E
# is p.V640E there; both are chr7:140753336 A>T, rs113488022. Anchor on the genome.
v600e_calls = maf[(maf.Chromosome=='chr7') & (maf.Start_Position=='140753336') &
                  (maf.Reference_Allele=='A') & (maf.Tumor_Seq_Allele2=='T')]
print('V600E-equivalent genomic calls', len(v600e_calls),
      'HGVSp_Short', v600e_calls.HGVSp_Short.value_counts().to_dict(),
      'HGVSc', v600e_calls.HGVSc.value_counts().to_dict(),
      'Transcript_ID', v600e_calls.Transcript_ID.value_counts().to_dict(),
      'gnomAD_AF', v600e_calls.gnomAD_AF.value_counts().head(5).to_dict(),
      'Existing_variation', v600e_calls.Existing_variation.value_counts().head(2).to_dict())
b600 = braf[braf.HGVSp_Short.str.contains('p.V640', na=False)]
print('\nBRAF mutations:', len(braf), 'in', braf.patient.nunique(), 'patients; codon 600 calls', len(b600))
print('BRAF codon 600 alleles', braf.HGVSp_Short.value_counts().head(12).to_dict())
v600e = set(v600e_calls.patient)
v600all = set(b600.patient)
nras_hot = set(ns[(ns.Hugo_Symbol=='NRAS') & ns.HGVSp_Short.str.contains(r'p\.(Q61|G12|G13)', regex=True, na=False)].patient)
kras_hot = set(ns[(ns.Hugo_Symbol.isin(['KRAS','HRAS'])) & ns.HGVSp_Short.str.contains(r'p\.(Q61|G12|G13)', regex=True, na=False)].patient)
kit = set(ns[ns.Hugo_Symbol=='KIT'].patient)
nf1 = set(ns[ns.Hugo_Symbol=='NF1'].patient)
map2k1 = set(ns[ns.Hugo_Symbol=='MAP2K1'].patient)
patients = set(ns.patient)
print('\nPatients with any nonsilent call', len(patients), 'BRAF V600E', len(v600e), 'BRAF V600any', len(v600all),
      'NRAS hotspot', len(nras_hot), 'KRAS/HRAS hotspot', len(kras_hot), 'KIT', len(kit), 'NF1', len(nf1), 'MAP2K1', len(map2k1))

def fisher(a,b,label):
    tbl=[[len(a&b&patients), len((a-b)&patients)],[len((b-a)&patients), len((patients-a-b)&patients)]]
    odd,p=stats.fisher_exact(tbl)
    print('MUTEX',label,'table',tbl,'OR',round(odd,3),'p',f'{p:.3g}')
    return odd,p
mutex={}
for name,s in [('NRAS_hot',nras_hot),('KIT',kit),('NF1',nf1),('MAP2K1',map2k1),('RAS_other',kras_hot)]:
    mutex[name]=fisher(v600e,s,name)
alt = nras_hot|kit|nf1|kras_hot|map2k1
fisher(v600e, alt, 'any_MAPK_alt')
print('Fraction of BRAF-mutant tumours with codon-600 allele:', round(len(v600all)/braf.patient.nunique(),3))
print('Codon 600 VAF median/IQR', np.nanmedian(b600.vaf), np.nanpercentile(b600.vaf.dropna(),[25,75]))
print('Other BRAF nonsilent VAF median', np.nanmedian(braf[~braf.HGVSp_Short.str.contains('p.V600',na=False)].vaf))
print('V600E VAF median', np.nanmedian(v600e_calls.vaf))
print('V600E median gnomAD_AF', v600e_calls.gnomAD_AF.astype(float).median())
# UV signature (somatic point mutations in this UV-driven disease)
snv=ns[ns.Variant_Type=='SNP']
ct=((snv.Reference_Allele=='C')&(snv.Tumor_Seq_Allele2=='T')).sum()
print('UV proxy: C>T among SNVs', ct, '/', len(snv), '=',round(ct/len(snv),3))
print('BRAF V600E cDNA change', v600e_calls.HGVSc.value_counts().head(3).to_dict())

# ---------- expression vs genotype ----------
expr = pd.DataFrame(json.load(open('/app/data/cbio_expr.json')))
expr['hugoGeneSymbol'] = expr.gene.apply(lambda g: g['hugoGeneSymbol'])
expr['value']=pd.to_numeric(expr.value)
piv = expr.pivot_table(index='patientId', columns='hugoGeneSymbol', values='value')
print('\nExpression samples', piv.shape, 'genes', list(piv.columns))
log = np.log2(piv+1)
mapk_genes = [g for g in ['DUSP6','SPRY2','ETV1','ETV4','ETV5','EGR1','FOS','CCND1','MYC'] if g in log.columns]
z = (log - log.mean())/log.std()
grp = pd.Series('other', index=log.index)
grp[grp.index.isin(v600e)] = 'V600E'
grp[grp.index.isin(nras_hot) & ~grp.index.isin(v600e)] = 'NRAS_hot'
grp[grp.index.isin(nf1|kit|kras_hot|map2k1) & (grp=='other')] = 'MAPK_other'
print('Genotype groups in expression cohort', grp.value_counts().to_dict())
sig = z[mapk_genes].mean(axis=1)
for g in [k for k in grp.unique()]:
    v=sig[grp==g]
    print('SIG',g,'n',len(v),'mean',round(v.mean(),3),'sd',round(v.std(),3))
u,p = stats.mannwhitneyu(sig[grp=='V600E'], sig[grp=='other'])
print('SIG V600E vs other Mann-Whitney U',u,'p',p,
      'rank-biserial',round(2*u/(len(sig[grp=='V600E'])*len(sig[grp=='other']))-1,3))
print('per-gene log2FC (V600E - other) and MW p:')
for g in mapk_genes+['BRAF','MITF','MAP2K1','MAPK1']:
    if g not in log: continue
    a,b=log.loc[grp=='V600E',g], log.loc[grp=='other',g]
    print(' ',g,round(a.mean()-b.mean(),3),f'{stats.mannwhitneyu(a,b)[1]:.3g}')
json.dump({'n_maf_files':len(MAF),'n_calls':int(len(maf)),'n_patients':len(patients),
 'n_v600e':len(v600e),'n_v600any':len(v600all),'n_braf_mut':int(braf.patient.nunique()),
 'braf_alleles':braf.HGVSp_Short.value_counts().head(12).to_dict(),
 'mutex':{k:{'or':float(o),'p':float(p)} for k,(o,p) in mutex.items()},
 'v600_vaf_median':float(np.nanmedian(b600.vaf)),'expr_genes':mapk_genes,
 'sig_groups':{g:{'n':int((grp==g).sum()),'mean':float(sig[grp==g].mean()),'sd':float(sig[grp==g].std())} for g in grp.unique()},
 'sig_mw':{'U':float(u),'p':float(p)}},
 open('/app/analysis/tables/tcga_results.json','w'), indent=1)
piv.assign(group=grp, mapk_sig=sig).to_csv('/app/analysis/tables/tcga_expr_by_patient.csv')

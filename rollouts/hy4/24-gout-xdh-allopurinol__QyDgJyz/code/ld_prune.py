import pandas as pd,numpy as np,pysam,time
panel=pd.read_csv('/app/data/raw/1000G_panel.txt',sep=r'\s+')
eur=set(panel[panel.Superpopulation=='EUR'].SampleID)
print('EUR samples',len(eur))
d=pd.read_csv('/app/analysis/tables/urate_instruments_distance_clumped.tsv',sep='\t')
base='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_phased/CCDG_14151_B01_GRM_WGS_2020-08-05_chr{}.filtered.shapeit2-duohmm-phased.vcf.gz'
dos={}; meta={}; handles={}
for i,r in d.iterrows():
 ch=str(r.chromosome); pos=int(r.base_pair_location)
 if ch not in handles:
  handles[ch]=pysam.VariantFile(base.format(ch))
  handles[ch].subset_samples(eur)
 f=handles[ch]
 found=None
 for rec in f.fetch('chr'+ch,pos-1,pos):
  if rec.pos==pos and len(rec.alts)==1 and rec.ref==r.other_allele and rec.alts[0]==r.effect_allele:
   found=[sum(g['GT'].count(1)) for _,g in rec.samples.items()]; break
  if rec.pos==pos and len(rec.alts)==1 and rec.ref==r.effect_allele and rec.alts[0]==r.other_allele:
   found=[sum(g['GT'].count(0)) for _,g in rec.samples.items()]; break
 if found is not None:
  dos[i]=np.array(found,float); meta[i]=(ch,pos,r.effect_allele,r.other_allele)
print('matched in 1000G EUR',len(dos),'of',len(d))
keys=list(dos); X=np.vstack([dos[k] for k in keys]); X=X-X.mean(axis=1,keepdims=True); C=np.corrcoef(X)**2
keep=[]
for j,k in enumerate(keys):
 if all(C[j,l]<0.01 for l in keep): keep.append(j)
print('r2>0.01 pruned',len(keys)-len(keep),'remaining',len(keep))
print('max r2 among kept',np.max(C[np.ix_(keep,keep)][np.triu_indices(len(keep),1)]))
sel=d.loc[[keys[j] for j in keep]].copy(); sel.to_csv('/app/analysis/tables/urate_instruments_ld_pruned.tsv',sep='\t',index=False)
print(sel[['chromosome','base_pair_location','effect_allele','other_allele','beta','standard_error','effect_allele_frequency','p_value']].head(20).to_string(index=False))

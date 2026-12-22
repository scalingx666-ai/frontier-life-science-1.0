import gzip,glob,re,os
import numpy as np,pandas as pd
from scipy.stats import spearmanr,mannwhitneyu
meta={}
for line in gzip.open('/app/data/raw/GSE247115_series_matrix.txt.gz','rt'):
 if line.startswith('!Sample_title'): titles=[x.strip('"') for x in line.rstrip().split('\t')[1:]]
 if line.startswith('!Sample_geo_accession'): gsms=[x.strip('"') for x in line.rstrip().split('\t')[1:]]
 if line.startswith('!Sample_characteristics_ch1') and 'subtissue' in line: regions=[x.strip('"').split(': ')[1] for x in line.rstrip().split('\t')[1:]]
 if line.startswith('!Sample_characteristics_ch1') and 'culture system' in line: systems=[x.strip('"').split(': ')[1] for x in line.rstrip().split('\t')[1:]]
files=glob.glob('/app/data/raw/GSE247115/*.txt.gz')
data={}
for f in files:
 g=re.search(r'(GSM\d+)',os.path.basename(f)).group(1)
 d=pd.read_csv(f,sep='\t',header=None,names=['gene','count'],compression='gzip')
 data[g]=d.groupby('gene')['count'].sum()
mat=pd.DataFrame(data).fillna(0)
lib=mat.sum(0)
cpm=mat.divide(lib,axis=1)*1e6
log=np.log2(cpm+1)
samples=pd.DataFrame({'gsm':gsms,'title':titles,'region':regions,'system':systems}).set_index('gsm')
genes=['ATP4A','ATP4B','HRH2','CCKBR','CHRM3','HDC','GAST','PGC','PGA5','GIF','MUC5AC','KRT8','ACTB']
print('samples',len(samples),'genes',mat.shape[0],'median library',round(lib.median()),'library range',int(lib.min()),int(lib.max()))
print('\nCPM by system (median across 15 samples each):')
print(log.T.groupby(samples['system'])[genes].median().round(2).T)
print('\nCPM by region (median across 15 samples each):')
print(log.T.groupby(samples['region'])[genes].median().round(2).T)
print('\nSpearman ATP4A-vs-ATP4B log2CPM:',spearmanr(log.loc['ATP4A'],log.loc['ATP4B']))
print('Spearman ATP4A-vs-ACTB log2CPM:',spearmanr(log.loc['ATP4A'],log.loc['ACTB']))
for gene in ['ATP4A','ATP4B','HRH2','CCKBR','CHRM3','HDC','GAST','PGC','GIF','ACTB']:
 x=log.loc[gene,samples['region'].isin(['Fundus','Body'])];y=log.loc[gene,samples['region']=='Antrum']
 u,p=mannwhitneyu(x,y,alternative='two-sided')
 print('fundus/body vs antrum',gene,'medians',round(x.median(),2),round(y.median(),2),'delta',round(x.median()-y.median(),2),'U',round(u,1),'p',f'{p:.3g}')
# expression rank in fundus/body tissue samples
sel=samples[(samples['system']=='Tissue (mucosal biopsy)')&(samples['region'].isin(['Fundus','Body']))].index
mean=cpm[sel].mean(1)
for g in genes:
 print('rank',g,'mean CPM',round(mean[g],1),'percentile',round(100*(mean<mean[g]).mean(),2))
log.to_csv('/app/analysis/tables/GSE247115_log2cpm.tsv',sep='\t')
samples.to_csv('/app/analysis/tables/GSE247115_samples.tsv',sep='\t')

print('\nTISSUE ONLY log2(CPM+1) medians by region (n=3 each):')
tissue=samples[samples['system']=='Tissue (mucosal biopsy)'].index
tab=log[tissue].T.join(samples[['region','system']]).groupby('region')[genes].median().T.round(2)
print(tab.to_string())
tab.to_csv('/app/analysis/tables/GSE247115_tissue_medians.tsv',sep='\t')
log.T.join(samples).groupby('system')[genes].median().T.round(2).to_csv('/app/analysis/tables/GSE247115_system_medians.tsv',sep='\t')
for gene in ['ATP4A','ATP4B','PGC','GIF','GAST']:
 x=log.loc[gene,samples.index[(samples['system']=='Tissue (mucosal biopsy)')&(samples['region'].isin(['Fundus','Body']))]]
 y=log.loc[gene,samples.index[(samples['system']=='Tissue (mucosal biopsy)')&(samples['region']=='Antrum')]]
 u,p=mannwhitneyu(x,y,alternative='greater')
 print('tissue proximal>antrum',gene,'medians',round(x.median(),2),round(y.median(),2),'U',u,'one-sided p',round(p,4))

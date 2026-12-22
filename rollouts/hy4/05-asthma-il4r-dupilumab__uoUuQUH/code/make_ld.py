import numpy as np, pandas as pd
p='/app/data/raw/1000G_chr16_27.2-27.6Mb.vcf'
panel=pd.read_csv('/app/data/raw/integrated_call_samples_v3.20130502.ALL.panel',sep='\t') if __import__('os').path.exists('/app/data/raw/integrated_call_samples_v3.20130502.ALL.panel') else None
if panel is None:
    import urllib.request
    urllib.request.urlretrieve('https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel','/app/data/raw/integrated_call_samples_v3.20130502.ALL.panel')
    panel=pd.read_csv('/app/data/raw/integrated_call_samples_v3.20130502.ALL.panel',sep='\t')
eur=set(panel[panel.super_pop=='EUR']["sample"])
with open(p) as f:
    for line in f:
        if line.startswith('#CHROM'):
            samples=line.rstrip('\n').split('\t')[9:]; break
idx=[i for i,s in enumerate(samples) if s in eur]
print('EUR samples present',len(idx))
pos=[]; ref=[]; alt=[]; G=[]
with open(p) as f:
    for line in f:
        if line.startswith('#'): continue
        c=line.rstrip('\n').split('\t')
        if len(c[1])!=0 and (len(c[3])!=1 or len(c[4])!=1 or ',' in c[4]): continue
        gt=[c[9+i].split(':')[0] for i in idx]
        # phased haploid -> sum alleles
        try: g=np.array([int(x.split('|')[0])+int(x.split('|')[1]) if '|' in x else int(x.split('/')[0])+int(x.split('/')[1]) for x in gt],dtype=np.float32)
        except (ValueError,IndexError): continue
        if np.isnan(g).any(): continue
        pos.append(int(c[1])); ref.append(c[3]); alt.append(c[4]); G.append(g)
G=np.array(G)
print('variants',G.shape)
np.savez_compressed('/app/analysis/tables/1000G_EUR_IL4R_region.npz',pos=np.array(pos),ref=np.array(ref),alt=np.array(alt),G=G,samples=np.array([samples[i] for i in idx]))
R=np.corrcoef(G)
np.save('/app/analysis/tables/1000G_EUR_LD.npy',R.astype(np.float32))
print('LD matrix saved',R.shape)

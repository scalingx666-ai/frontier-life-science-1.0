import pysam, pandas as pd, numpy as np, requests, io
url='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr17.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz'
panel=requests.get('https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel').text.strip().splitlines()
pan=pd.DataFrame([x.split('\t') for x in panel[1:]],columns=panel[0].split('\t')[:4])
eur=pan[pan.super_pop=='EUR']['sample'].tolist()
f=pysam.VariantFile(url)
names=list(f.header.samples); idx=[names.index(s) for s in eur]
records=[]; dos=[]
for r in f.fetch('17',39900000,40200000):
    if r.id is not None: continue
    if len(r.ref)!=1 or len(r.alts)!=1 or len(r.alts[0])!=1: continue
    g=[r.samples[i]['GT'] for i in idx]
    if any(a is None or b is None for a,b in g): continue
    d=np.array([a+b for a,b in g],dtype=float)
    if 0<d.mean()<2:
        records.append((r.pos,r.ref,r.alts[0],float(d.mean()/2)))
        dos.append(d)
mat=np.array(dos)
df=pd.DataFrame(records,columns=['pos37','ref','alt','alt_freq'])
df.to_csv('/app/data/genetics/1000G_EUR_chr17_39.9-40.2Mb_variants.tsv',sep='\t',index=False)
np.save('/app/data/genetics/1000G_EUR_chr17_dosages.npy',mat)
print('EUR n',len(eur),'variants',len(df),'matrix',mat.shape)
print(df.head().to_string(index=False))

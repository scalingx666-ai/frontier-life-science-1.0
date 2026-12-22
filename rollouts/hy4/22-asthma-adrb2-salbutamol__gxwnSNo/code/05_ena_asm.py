import requests, json, zlib, csv, re, time
import numpy as np, pandas as pd
GENES={'ADRB2':'ENSG00000169252','ADRB1':'ENSG00000043591','ADRB3':'ENSG00000188778','VIPR1':'ENSG00000114812','VIPR2':'ENSG00000106018','PTGER4':'ENSG00000171522','CHRM3':'ENSG00000133020','HRH1':'ENSG00000087082','EDNRA':'ENSG00000151617','GNAS':'ENSG00000087460','ADCY9':'ENSG00000121289','PRKACA':'ENSG00000172031','MYLK':'ENSG00000065534','ACTA2':'ENSG00000107796','TAGLN':'ENSG00000149591','PDE4D':'ENSG00000113448','NR4A1':'ENSG00000123358','RGS2':'ENSG00000116748'}
# 1. Ensembl cDNA sequences
r=requests.post('https://rest.ensembl.org/sequence/id',headers={'Content-Type':'application/json','Accept':'application/json'},data=json.dumps({'ids':list(GENES.values()),'type':'cdna'}),timeout=120)
print('ensembl',r.status_code,len(r.content))
seqs={}
byid={}
for x in r.json():
    if 'seq' in x: byid.setdefault(x.get('query',x.get('id')),[]).append(x['seq'])
for k,v in GENES.items():
    if v in byid: seqs[k]=max(byid[v],key=len)
print('transcripts per gene',{k:len(v) for k,v in byid.items()})
print('cDNAs',{k:len(v) for k,v in seqs.items()})
json.dump(seqs,open('tables/ensembl_cdnas.json','w'))
K=31
kmers={}; allsets={}
comp=str.maketrans('ACGTN','TGCAN')
for g,s in seqs.items():
    k=set()
    for i in range(len(s)-K+1):
        x=s[i:i+K]
        if 'N' in x: continue
        k.add(x); k.add(x.translate(comp)[::-1])
    kmers[g]=k; allsets[g]=set(k)
# remove k-mers shared between genes (paralog cross-mapping)
for g in kmers:
    other=set().union(*[kmers[h] for h in kmers if h!=g])
    kmers[g]=kmers[g]-other
print('unique 31-mers per gene',{g:len(v) for g,v in kmers.items()})

# 2. ENA design table
ena=pd.read_csv('ena_SRP033351.tsv',sep='\t').dropna(subset=['experiment_title'])
ena=ena[ena['experiment_title'].str.contains('GSM12758')]
print('ENA runs',len(ena))
# SOFT characteristics
soft=open('geo/GSE52778_SOFT_full.txt',errors='ignore').read()
samples={}
for block in soft.split('^SAMPLE = ')[1:]:
    gsm=re.search(r'!Sample_geo_accession = (GSM\d+)',block)
    title=re.search(r'!Sample_title = (.+)',block)
    chars=re.findall(r'!Sample_characteristics_ch1 = (.+)',block)
    if gsm: samples[gsm.group(1)]={'title':title.group(1).strip() if title else '', 'chars':[c.strip() for c in chars]}
rows=[]
for _,r in ena.iterrows():
    m=re.search(r'(GSM\d+): ([^ ]+)',r['experiment_title'])
    if not m: continue
    gsm,title=m.group(1),m.group(2)
    c=samples.get(gsm,{}).get('chars',[])
    treat=next((x.split(': ')[1] for x in c if x.startswith('treatment: ')),'')
    donor=next((x.split(': ')[1] for x in c if x.startswith('cell line: ')),'')
    url=r['fastq_ftp'].split(';')[0]
    rows.append(dict(run=r['run_accession'],gsm=gsm,title=title,treatment=treat,donor=donor,url='https://'+url))
design=pd.DataFrame(rows).drop_duplicates('run')
design.to_csv('tables/asm_design.csv',index=False)
print(design[['run','gsm','title','treatment','donor']].to_string(index=False))

# 3. stream first 10 MB of each FASTQ and count exact 31-mer matches
def count_reads(url,nbytes=10000000):
    r=requests.get(url,headers={'Range':f'bytes=0-{nbytes-1}'},timeout=180)
    if r.status_code not in (200,206): raise RuntimeError((r.status_code,url))
    d=zlib.decompressobj(16+zlib.MAX_WBITS)
    txt=d.decompress(r.content).decode('ascii',errors='ignore')
    lines=txt.split('\n')
    counts={g:0 for g in kmers}; nread=0; nbase=0
    for i in range(0,len(lines)-3,4):
        s=lines[i+1].strip().upper()
        if not s or not s.startswith(('A','C','G','T','N')): continue
        nread+=1; nbase+=len(s)
        found=set()
        for j in range(len(s)-K+1):
            x=s[j:j+K]
            if 'N' in x: continue
            for g,ks in kmers.items():
                if x in ks: found.add(g)
        for g in found: counts[g]+=1
    return nread,nbase,counts,len(r.content)
res=[]
for _,row in design.iterrows():
    t=time.time()
    try: nread,nbase,c,nb=count_reads(row['url'])
    except Exception as e:
        print('FAIL',row['run'],e); continue
    rec=dict(run=row['run'],gsm=row['gsm'],treatment=row['treatment'],donor=row['donor'],nreads=nread,bytes=nb)
    for g in kmers: rec[g]=c[g]; rec[g+'_cpm']=1e6*c[g]/nread
    res.append(rec)
    print(row['run'],row['title'],'reads',nread,'ADRB2',c['ADRB2'],'ADRB1',c['ADRB1'],'ACTA2',c['ACTA2'],'secs',round(time.time()-t,1),flush=True)
df=pd.DataFrame(res); df.to_csv('tables/ena_kmer_counts.csv',index=False)
print('\n== counts per million reads, untreated and albuterol ASM (paired donors)')
cols=['run','donor','treatment','nreads','ADRB2_cpm','ADRB1_cpm','CHRM3_cpm','HRH1_cpm','VIPR1_cpm','GNAS_cpm','ACTA2_cpm','NR4A1_cpm','RGS2_cpm']
print(df[df.treatment.isin(['Untreated','Albuterol'])][cols].sort_values(['donor','treatment']).round(2).to_string(index=False))

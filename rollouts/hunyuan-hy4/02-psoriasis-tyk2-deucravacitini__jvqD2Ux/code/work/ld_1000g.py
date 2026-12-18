import pysam, numpy as np, pandas as pd, requests, io, pickle, os
CACHE="work/recs_1000G.pkl"
if os.path.exists(CACHE):
    recs=pickle.load(open(CACHE,"rb")); eur=pickle.load(open(CACHE.replace("recs","eur"),"rb"))
else:
    vcfurl="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/release/20190312_biallelic_SNV_and_INDEL/ALL.chr19.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz"
    tb=pysam.VariantFile(vcfurl)
    panel=requests.get("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel",timeout=30).text
    pan=pd.read_csv(io.StringIO(panel),sep="\t")
    eur=pan[pan.super_pop=="EUR"]["sample"].tolist()
    samples=list(tb.header.samples); idx=[samples.index(s) for s in eur if s in samples]
    print("n samples total/EUR",len(samples),len(idx),flush=True)
    recs=[]
    for rec in tb.fetch("19",10340000,10400000):
        if len(rec.ref)>1 or any(len(a)>1 for a in rec.alts or []): continue
        g=np.array([[int(v) for v in rec.samples[i]['GT']] for i in idx],dtype=float)
        recs.append((rec.pos,rec.ref,rec.alts[0],rec.id,g.sum(axis=1)))
    pickle.dump(recs,open(CACHE,"wb")); pickle.dump(eur,open(CACHE.replace("recs","eur"),"rb+")) if False else pickle.dump(eur,open(CACHE.replace("recs","eur"),"wb"))
print("n biallelic SNVs",len(recs),flush=True)
fin=pd.read_csv("tables/finngen_R10_psoriasis_TYK2region.tsv",sep="\t")
fin['key']=fin.chrom.astype(str)+":"+fin.pos.astype(str)+":"+fin.ref+":"+fin.alt
fkeys=set(fin.key)
D={}
for pos,ref,alt,rid,g in recs:
    if f"19:{pos}:{ref}:{alt}" in fkeys: D[f"19:{pos}:{ref}:{alt}"]=(rid,g,pos)
    if f"19:{pos}:{alt}:{ref}" in fkeys: D[f"19:{pos}:{alt}:{ref}"]=(rid,2-g,pos)
print("matched finngen variants",len(D),flush=True)
keys=list(D.keys()); G=np.array([D[k][1] for k in keys])
R=np.corrcoef(G); np.fill_diagonal(R,1.0)
pickle.dump(dict(keys=keys,R=R,rsids={k:D[k][0] for k in keys},G=G,eur=eur),open("work/finngen_1000G_EUR_LD.pkl","wb"))
print("LD eigen min",np.linalg.eigvalsh(R).min(),"shape",R.shape,flush=True)
out=pd.DataFrame({"key":keys,"rsid":[D[k][0] for k in keys],"pos":[D[k][2] for k in keys],
                  "eur_alt_freq":[g.mean()/2 for g in G]})
out.to_csv("tables/matched_variants_LD.tsv",sep="\t",index=False)

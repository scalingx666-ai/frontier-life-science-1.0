"""Remote tabix regional lookups across independent migraine GWAS sumstats (GRCh38 harm)."""
import pysam, json, re
base='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/'
studies={
 'GCST90000016':'GCST90000001-GCST90001000/GCST90000016/harmonised/GCST90000016.h.tsv.gz',
 'GCST90671940':'GCST90671001-GCST90672000/GCST90671940/harmonised/GCST90671940.h.tsv.gz',
 'GCST90468142':'GCST90468001-GCST90469000/GCST90468142/harmonised/GCST90468142.h.tsv.gz',
 'GCST90271641':'GCST90271001-GCST90272000/GCST90271641/harmonised/GCST90271641.h.tsv.gz',
 'GCST90129450':'GCST90129001-GCST90130000/GCST90129450/harmonised/GCST90129450.h.tsv.gz',
 'GCST90727115':'GCST90727001-GCST90728000/GCST90727115/harmonised/GCST90727115.h.tsv.gz',
 'GCST90038646':'GCST90038001-GCST90039000/GCST90038646/harmonised/33959723-GCST90038646-EFO_0003821.h.tsv.gz'}
regions={'CALCA':('11',14700000,15300000),'CALCRL':('2',186900000,187800000),'RAMP1':('2',237600000,238200000),'LRP1':('12',56800000,57500000)}
out={}
for name,path in studies.items():
    url=base+path
    try:
        tb=pysam.TabixFile(url); hdr=(list(tb.header)[-1].lstrip('#') if tb.header else '').split('\t')
        sample=[l.split('\t') for l in tb.fetch('1',1000000,1100000)][:30]
        if sample:
            cand=[]
            for i in range(4,len(sample[0])):
                try: v=[float(r[i]) for r in sample]
                except: continue
                if sum(0<=x<=1 for x in v)>=0.8*len(v) and any(abs(x-round(x))>1e-6 for x in v): cand.append(i)
            pi=7 if 7<len(sample[0]) else (cand[0] if cand else None)
        else: pi=None
        print('===',name,'header',hdr[:12],'sample cols',sample[0][:12] if sample else None,'pcol',pi,'contigs',len(tb.contigs))
        if pi is None: continue
        for reg,(c,lo,hi) in regions.items():
            try: rows=[l.split('\t') for l in tb.fetch(c,lo,hi)]
            except Exception as e: print('  fetch err',reg,str(e)[:100]); continue
            ps=[float(r[pi]) for r in rows if r[pi] not in ('NA','','.')]
            if ps: print('  ',reg,'n',len(ps),'minp',min(ps),'n<5e-8',sum(p<5e-8 for p in ps),'n<1e-5',sum(p<1e-5 for p in ps))
            out[(name,reg)]={'n':len(ps),'minp':min(ps) if ps else None,'n5e8':sum(p<5e-8 for p in ps)}
    except Exception as e: print('===',name,'ERR',type(e).__name__,str(e)[:200])
json.dump({f'{k[0]}|{k[1]}':v for k,v in out.items()},open('/app/analysis/results/multi_region.json','w'),indent=1)

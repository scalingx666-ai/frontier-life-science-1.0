"""Extract raw gnomAD v4.1 genome variant records at the PKLR locus (GRCh38)."""
import pysam, gzip, json
URL='https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/gnomad.genomes.v4.1.sites.chr1.vcf.bgz'
tb=pysam.TabixFile(URL)
header=[l for l in tb.header if l.startswith('##INFO=')]
rows=[]
for line in tb.fetch('chr1',155289265,155301443):
    f=line.split('\t')
    info=dict(x.split('=',1) if '=' in x else (x,'1') for x in f[7].strip().split(';'))
    rows.append({'pos':int(f[1]),'id':f[2],'ref':f[3],'alt':f[4],'filter':f[6],'AC':int(info['AC']),
                'AN':int(info['AN']),'AF':float(info['AF']),'nhomalt':int(info.get('nhomalt',0)),
                'fafmax':float(info.get('fafmax_faf95_max',0))})
json.dump(rows,open('/app/data/gnomad_pklr.json','w'))
print('sites',len(rows),'span',min(r['pos'] for r in rows),max(r['pos'] for r in rows))
print('AF quantiles',[round(sorted(r['AF'] for r in rows)[int(q*(len(rows)-1))],7) for q in [0,.25,.5,.75,.9,.99,1]])
print('nhomalt>0 sites',sum(r['nhomalt']>0 for r in rows),'PASS',sum(r['filter']=='PASS' for r in rows))
print('example',rows[0])

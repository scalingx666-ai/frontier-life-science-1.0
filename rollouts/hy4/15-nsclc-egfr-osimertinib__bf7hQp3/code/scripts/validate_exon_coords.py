import requests,pandas as pd
mut=pd.read_csv('/app/data/ccle_EGFR_mutations.csv')
tr=requests.get('https://rest.ensembl.org/lookup/id/ENST00000275493?expand=1',headers={'Content-Type':'application/json'},timeout=30).json()
exons=sorted(tr['Exon'],key=lambda e:e['start'])
print('ENST00000275493 exons',len(exons),'exon19 GRCh38',exons[18]['start'],exons[18]['end'],'exon20',exons[19]['start'],exons[19]['end'],'exon21',exons[20]['start'],exons[20]['end'])
pos=[55242465,55249071,55259515]
for p in pos:
 j=requests.get(f'https://rest.ensembl.org/map/human/GRCh37/7:{p}-{p}/GRCh38',headers={'Content-Type':'application/json'},timeout=30).json()['mappings'][0]['mapped']
 gp=j['start']; rank=[i+1 for i,e in enumerate(exons) if e['start']<=gp<=e['end']]
 print('GRCh37',p,'-> GRCh38',gp,'exon rank',rank)
# list all in-frame deletions in 744-753 protein interval and their genomic starts
d=mut[mut.mutationType.astype(str).str.contains('In_Frame_Del',case=False,na=False)&mut.proteinPosStart.between(744,747)&mut.proteinPosEnd.between(748,753)]
print('\nCandidate exon19 in-frame deletions:')
print(d[['sampleId','proteinChange','proteinPosStart','proteinPosEnd','startPosition']].drop_duplicates().sort_values('proteinChange').to_string(index=False))

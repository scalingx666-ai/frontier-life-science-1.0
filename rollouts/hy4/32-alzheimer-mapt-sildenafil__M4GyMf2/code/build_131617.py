import csv, re, pandas as pd, numpy as np, pickle
D='/app/data/ftp/'
E=pd.read_pickle('/app/data/GSE131617_genelevel.pkl')
E=E[E['ID_REF'].astype(str).str.match(r'^\d+$')].copy()
E['ID_REF']=E['ID_REF'].astype(int)
ids=set(E.ID_REF)
print('expression',E.shape)
mapping={}
with open(D+'GPL5175_full.txt',errors='replace') as fh:
    for l in fh:
        if l.startswith('!platform_table_begin'): break
    r=csv.DictReader(fh,delimiter='\t')
    for row in r:
        try: pid=int(row['ID'])
        except: continue
        if pid not in ids: continue
        ga=row.get('gene_assignment') or ''
        syms=[]
        for chunk in ga.split('///'):
            p=[x.strip() for x in chunk.split('//')]
            if len(p)>1 and p[1] and p[1]!='---': syms.append(p[1])
        mapping[pid]=sorted(set(syms))
print('mapped',len(mapping),'of',len(ids),'with symbol',sum(bool(v) for v in mapping.values()))
pickle.dump(mapping,open('/app/data/GPL5175_map.pkl','wb'))
print('MAPT probes',[k for k,v in mapping.items() if 'MAPT' in v])
print('neuronal markers',{g:[k for k,v in mapping.items() if g in v] for g in ['RBFOX3','SNAP25','SYT1','MAP2','NEFL','GFAP','AQP4','PDE5A','APP','APOE','GSK3B']})
# sample metadata
meta={}
import gzip
with gzip.open(D+'GSE131617_GPL5175_matrix.gz','rt') as fh:
    for l in fh:
        if l.startswith('!series_matrix_table_begin'): break
        if l.startswith('!Sample_'):
            p=l.rstrip('\n').split('\t'); meta.setdefault(p[0],[]).append([v.strip('"') for v in p[1:]])
sm=meta['!Sample_geo_accession'][0]; titles=meta['!Sample_title'][0]
ch=meta['!Sample_characteristics_ch1']
rows=[]
for i,s in enumerate(sm):
    t=titles[i]
    stage=re.search(r'stage_(.+?)_subject',t).group(1)
    reg=re.search(r'_(\w+) \(gene-level\)',t).group(1)
    subj=ch[0][i].split(': ')[1]
    sex=[c for c in ch if c[i].startswith('Sex')][0][i].split(': ')[1]
    bstage=[c for c in ch if c[i].startswith('braak nft stage')][0][i].split(': ')[1]
    rows.append(dict(gsm=s,title=t,stage=stage,region=reg,subject=subj,sex=sex,braak_sample=bstage))
S=pd.DataFrame(rows)
print('samples',S.shape,'stage counts',S.groupby('stage').subject.nunique().to_dict())
print('regions',S.region.value_counts().to_dict())
# subject table
import openpyxl
w=openpyxl.load_workbook(D+'GSE131617_subject_info.xlsx',read_only=True)
sh=w['Supple_Table_S8']
recs=[]
for row in sh.iter_rows(min_row=6,max_row=76,values_only=True):
    if row[3]: recs.append(dict(subject=row[3],diagnosis=row[4],sex=row[5],braak_nft=str(row[6]),sp=str(row[7]),apoe=row[8],age=row[9],pmi=row[10],brain_weight=row[11]))
C=pd.DataFrame(recs)
print('subjects',C.shape); print(C.diagnosis.value_counts().to_dict()); print(C.braak_nft.value_counts().to_dict())
print('merged',S.merge(C,on='subject',how='left',suffixes=('','_x')).shape)
S.to_csv('/app/analysis/tables/GSE131617_samples.csv',index=False)
C.to_csv('/app/analysis/tables/GSE131617_subjects.csv',index=False)

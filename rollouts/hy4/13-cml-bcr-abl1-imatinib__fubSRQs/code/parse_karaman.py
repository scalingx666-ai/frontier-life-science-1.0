import pdfplumber, pandas as pd, numpy as np, json, re, os
pdf='/app/data/nbt1358_supp.pdf'
frames=[]
with pdfplumber.open(pdf) as p:
    for pageno in range(7,22):
        tabs=p.pages[pageno].extract_tables()
        assert len(tabs)==1,(pageno,len(tabs))
        tab=tabs[0]
        hdr=[re.sub(r'[\s\-/]+','',x or '').replace('\n','') for x in tab[0]]
        # repair slash/dash fragments from PDF text extraction: use original labels
        orig=tab[0]
        for j,x in enumerate(orig):
            x=(x or '').replace('\n','')
            if x in ['-','']: continue
            if x=='BMS-387032/SNS\n032': hdr[j]='BMS-387032/SNS-032'
            elif x=='CHIR-258/TKI-258' and hdr[j]=='': hdr[j]='CHIR-258/TKI-258'
            else: hdr[j]=x
        rows=[]
        for ri,r in enumerate(tab[1:]):
            key=(r[0],r[1],r[2],ri)
            for j in range(3,len(r)):
                v=(r[j] or '').strip()
                rows.append((key[0],key[1],key[2],ri,hdr[j],float(v) if v else np.nan,pageno+1))
        frames.append(pd.DataFrame(rows,columns=['accession','symbol','target','row','drug','Kd_nM','page']))
D=pd.concat(frames,ignore_index=True)
# table headers split over columns; only use clearly named drug columns
bad=D.drug.str.contains('Accession|Entrez|Kinase|^$|^-$',case=False,regex=True)
print('all labels',sorted(D.drug.unique()))
D=D[~bad].copy()
# duplicates occur where header was split; keep first non-null per key/drug
D=D.sort_values('Kd_nM').drop_duplicates(['accession','symbol','target','row','drug'])
wide=D.pivot_table(index=['accession','symbol','target','row'],columns='drug',values='Kd_nM',aggfunc='first').reset_index()
# page layout repeats kinase blocks three times; recover order by row index + page triplet
# each group of 3 pages covers same 3 row blocks; use target key as stable identifier
mat=D.pivot_table(index=['accession','symbol','target'],columns='drug',values='Kd_nM',aggfunc='first').reset_index()
print('unique kinase constructs',len(mat),'drug columns',len(mat.columns)-3)
print('imatinib nonblank',mat.Imatinib.notna().sum())
print(mat.loc[mat.Imatinib.notna(),['symbol','target','Imatinib']].sort_values('Imatinib').to_string(index=False))
mat.to_csv('/app/analysis/kinome_kd_matrix.csv',index=False)
# Compute selectivity metrics on 317 constructs, treating blank as >10000 nM
x=mat.Imatinib.fillna(10001).to_numpy(float)
sel3000=(x<=3000).sum()/len(x); sel100=(x<=100).sum()/len(x); sel1000=(x<=1000).sum()/len(x)
print('N',len(x),'S(3uM)',sel3000,'S(100nM)',sel100,'S(1uM)',sel1000)
print('blank count',mat.Imatinib.isna().sum(),'measured <=10000 count',mat.Imatinib.notna().sum())
print('hits <=100nM:',', '.join(f'{r.target}:{r.Imatinib:g}' for r in mat.loc[mat.Imatinib<=100].sort_values('Imatinib').itertuples()))
print('hits 100-1000 nM:',', '.join(f'{r.target}:{r.Imatinib:g}' for r in mat.loc[(mat.Imatinib>100)&(mat.Imatinib<=1000)].sort_values('Imatinib').itertuples()))
print('hits 1000-3000 nM:',', '.join(f'{r.target}:{r.Imatinib:g}' for r in mat.loc[(mat.Imatinib>1000)&(mat.Imatinib<=3000)].sort_values('Imatinib').itertuples()))
print('hits >3000 nM:',', '.join(f'{r.target}:{r.Imatinib:g}' for r in mat.loc[mat.Imatinib>3000].sort_values('Imatinib').itertuples()))

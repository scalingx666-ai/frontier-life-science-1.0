"""Use SAbDab2 IMGT numbering (allowed antibody structure resource) to annotate DX-2930 CDRs."""
import requests, json, numpy as np, pandas as pd
d=requests.get('https://sabdab.opig.stats.ox.ac.uk/api/frontend/pdb/pdb_00004ogy',timeout=60).json()
json.dump(d,open('/app/analysis/data/sabdab_4ogy.json','w'))
rows=[]
for ai in d['antibody_instances']:
    h=ai['heavy_like_segment']['numbering']; l=ai['light_like_segment']['numbering']
    print('antibody instance',ai['id'],'cdr1/2/3 H',ai['heavy_like_segment']['cdr1'],ai['heavy_like_segment']['cdr2'],ai['heavy_like_segment']['cdr3'])
    print('cdr1/2/3 L',ai['light_like_segment']['cdr1'],ai['light_like_segment']['cdr2'],ai['light_like_segment']['cdr3'])
    for seg,chain,cdrs in [(h,'H',[(27,38,'H-CDR1'),(56,65,'H-CDR2'),(105,117,'H-CDR3')]),
                          (l,'L',[(27,38,'L-CDR1'),(56,65,'L-CDR2'),(105,117,'L-CDR3')])]:
        idx=0
        for (pos,ins),aa in seg:
            pos=int(pos)
            if aa!='-': idx+=1
            name='framework'
            for a,b,nm in cdrs:
                if a<=pos<=b: name=nm
            rows.append(dict(chain=chain,linear_resnum=idx if aa!='-' else None,
                             imgt_position=pos,imgt_insertion=ins,aa=aa,region=name))
s=pd.DataFrame(rows); s.to_csv('/app/analysis/tables/sabdab_imgt_numbering.tsv',sep='\t',index=False)
for c in ['H','L']:
    q=s[(s.chain==c)&(s.region!='framework')]
    print(c,{r: sorted(set(q[q.region==r].linear_resnum.dropna().astype(int))) for r in q.region.unique()})

import cellxgene_census, pandas as pd, numpy as np, json
CV='2025-11-08'
with cellxgene_census.open_soma(census_version=CV) as census:
    hs=census['census_data']['homo_sapiens']
    lung=hs.obs.read(value_filter="tissue_general == 'lung'",column_names=['soma_joinid','cell_type','tissue','disease','assay','dataset_id','is_primary_data','raw_sum']).concat().to_pandas()
    print('lung cells',len(lung))
    print('lung tissues',lung['tissue'].value_counts().head(20).to_dict())
    ct=lung['cell_type'].value_counts()
    print('lung cell types',len(ct)); print(ct.head(50).to_string())
    print('smooth labels',[x for x in ct.index if 'smooth' in x.lower() or 'pericyte' in x.lower()])
    lung.to_pickle('tables/lung_obs.pkl')

import pandas as pd
f=pd.read_csv('/app/data/CCLE_Fusions_20181130.txt',sep='\t',low_memory=False)
a=pd.read_csv('/app/data/Cell_lines_annotations_20181226.txt',sep='\t',low_memory=False)
z=f[(f.LeftGene=='BCR')&(f.RightGene=='ABL1')].copy()
# choose strongest splice-junction call per cell line
z=z.sort_values(['JunctionReadCount','SpanningFragCount'],ascending=False).drop_duplicates('BroadID')
z=z.merge(a[['depMapID','Name','type_refined','Hist_Subtype1']],left_on='BroadID',right_on='depMapID',how='left')
print('BCR--ABL1 calls total',len(f[(f.LeftGene=='BCR')&(f.RightGene=='ABL1')]),'distinct lines',z.shape[0])
print(z[['Name','type_refined','Hist_Subtype1','JunctionReadCount','SpanningFragCount','LeftBreakpoint','RightBreakpoint','SpliceType','LargeAnchorSupport','pass']].sort_values(['type_refined','Name']).to_string(index=False))
print('\nstrong calls >=50 junction and >=20 spanning:',len(z[(z.JunctionReadCount>=50)&(z.SpanningFragCount>=20)]))
print('CML among strong:',len(z[(z.type_refined=='CML')&(z.JunctionReadCount>=50)&(z.SpanningFragCount>=20)]))
print('non-CML among strong:',z[(z.type_refined!='CML')&(z.JunctionReadCount>=50)&(z.SpanningFragCount>=20)][['Name','type_refined']].drop_duplicates().to_string(index=False))
# DNA translocation calls
x=pd.read_excel('/app/data/CCLE_translocations_SvABA_20181221.xlsx')
print('\nSvABA columns',x.columns.tolist(),'shape',x.shape)
for c in x.columns:
 if x[c].astype(str).str.contains('BCR',case=False).any():
  print('BCR hits in',c, x[x[c].astype(str).str.contains('BCR',case=False)].head(20).to_string(index=False))

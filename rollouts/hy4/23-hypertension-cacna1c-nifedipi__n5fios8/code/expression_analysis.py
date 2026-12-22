#!/usr/bin/env python3
"""GTEx bulk and single-nucleus expression analysis for CACNA1C and Cav alpha1 paralogs."""
import requests,json,statistics
base='https://gtexportal.org/api/v2'; ds='gtex_v8'
genes=['CACNA1C','CACNA1D','CACNA1S','CACNA1F','CACNA1A','CACNA1B','CACNA1E','CACNA1G','CACNA1H','CACNA1I']
gids={}
for g in genes:
 j=requests.get(base+'/reference/gene',params={'geneId':g,'genomeBuild':'GRCh38/hg38'},timeout=30).json()
 d=[x for x in j.get('data',[]) if x['geneSymbolUpper']==g]
 if d: gids[g]=d[0]['gencodeId']
print('gencode IDs',gids)
expr={}
for g,gid in gids.items():
 j=requests.get(base+'/expression/medianGeneExpression',params={'gencodeId':gid,'datasetId':ds,'itemsPerPage':250},timeout=30).json()
 expr[g]={x['tissueSiteDetailId']:x['median'] for x in j['data']}
print('n tissues',{g:len(v) for g,v in expr.items()})
# summary for CACNA1C
c=expr['CACNA1C']; ranked=sorted(c.items(),key=lambda kv:kv[1],reverse=True)
out={'gencode':gids,'CACNA1C_rank_high_to_low':ranked,'CACNA1C_selected':{k:c.get(k) for k in ['Artery_Aorta','Artery_Tibial','Artery_Coronary','Heart_Atrial_Appendage','Heart_Left_Ventricle','Whole_Blood','Brain_Cortex','Muscle_Skeletal','Esophagus_Muscularis']},
 'paralog_TPM_arteries_and_heart':{g:{k:expr[g].get(k) for k in ['Artery_Aorta','Artery_Tibial','Artery_Coronary','Heart_Atrial_Appendage','Heart_Left_Ventricle']} for g in genes}}
# single-nucleus enrichment
sn=json.load(open('/app/analysis/gtex_snrna_CACNA1C.json'))
snout=[]
for t in sn['data']:
 cts=t['cellTypes']; vals=[x['meanWithZeros'] for x in cts]; med=statistics.median(vals)
 for x in cts:
  snout.append({'tissue':t['tissueSiteDetailId'],'cellType':x['cellType'],'nNuclei':x['count'],
                'meanWithZeros':x['meanWithZeros'],'medianWithoutZeros':x['medianWithoutZeros'],
                'numZeros':x['numZeros'],'fold_over_tissue_median_celltype':x['meanWithZeros']/med if med>0 else None})
out['snRNA_celltype_expression']=snout
out['snRNA_target_celltypes']={}
for label,pred in [('pericyte_SMC',lambda x:'Pericyte/SMC' in x),('smooth_myocyte',lambda x:'Myocyte (smooth muscle)' in x),('cardiac_myocyte',lambda x:'Myocyte (cardiac)' in x)]:
 rows=[x for x in snout if pred(x['cellType'])]
 out['snRNA_target_celltypes'][label]={'n_observations':len(rows),'median_meanWithZeros':statistics.median(x['meanWithZeros'] for x in rows),
   'median_fold_over_tissue_median':statistics.median(x['fold_over_tissue_median_celltype'] for x in rows),'rows':rows}
allfolds=[x['fold_over_tissue_median_celltype'] for x in snout]
out['snRNA_ncelltypes']=len(snout); out['snRNA_median_fold_all']=statistics.median(allfolds)
json.dump(out,open('/app/analysis/expression_analysis.json','w'),indent=2)
print('\nTop CACNA1C bulk tissues:',ranked[:12])
print('Selected:',out['CACNA1C_selected'])
print('\nParalog artery/heart:',json.dumps(out['paralog_TPM_arteries_and_heart'],indent=2))
print('\nsnRNA target cells:',{k:{kk:vv for kk,vv in v.items() if kk!='rows'} for k,v in out['snRNA_target_celltypes'].items()})
print('overall median fold',out['snRNA_median_fold_all'])

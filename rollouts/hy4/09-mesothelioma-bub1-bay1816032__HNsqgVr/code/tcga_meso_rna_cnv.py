import tarfile,csv,io,json
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

rna_map=json.load(open('gdc_rna_map.json'))
burden=pd.read_csv('TCGA_MESO_CNV_burden.csv')
SAC=['BUB1','BUB1B','BUB3','MAD1L1','MAD2L1','MAD2L2','CDC20','TTK','AURKB','PLK1','SGO1','SGO2','CENPE','CENPF','KNL1','NDC80','MIS12','DSN1','NSL1','ZW10','ZWILCH','KNTC1','TRIP13','PTTG1','ANAPC1','ANAPC4','ANAPC5','ANAPC7','CDC16','CDC23']
rows=[]
with tarfile.open('/app/data/TCGA_MESO_RNAseq_counts.tar.gz','r:gz') as tf:
    for member in tf:
        if not member.name.endswith('augmented_star_gene_counts.tsv'): continue
        file_id=member.name.split('/')[0]
        case=rna_map.get(file_id)
        if case is None: continue
        with tf.extractfile(member) as fh:
            text=io.TextIOWrapper(fh)
            next(text)
            reader=csv.DictReader(text,delimiter='\t')
            gene_total=0; bub1_count=np.nan; tpm={}
            for row in reader:
                gene=row['gene_name']
                if not gene or gene.startswith('N_'): continue
                count=float(row['unstranded']); gene_total+=count
                if gene in SAC: tpm[gene]=float(row['tpm_unstranded'])
                if gene=='BUB1': bub1_count=count
            rows.append({'file_id':file_id,'case':case,'gene_total':gene_total,'BUB1_count':bub1_count,'BUB1_cpm':1e6*bub1_count/gene_total,'BUB1_TPM':tpm.get('BUB1',np.nan),**{f'tpm_{g}':tpm.get(g,np.nan) for g in SAC}})
expr=pd.DataFrame(rows)
print('RNA files parsed',len(expr),'unique cases',expr.case.nunique(),'duplicated cases',int(expr.case.duplicated().sum()))
print('BUB1 TPM quantiles',expr.BUB1_TPM.quantile([0,.25,.5,.75,1]).round(3).to_dict())
print('BUB1 CPM quantiles',expr.BUB1_cpm.quantile([0,.25,.5,.75,1]).round(3).to_dict())
ec=expr.groupby('case').median(numeric_only=True)
tpm_cols=[f'tpm_{g}' for g in SAC]
zt=pd.DataFrame(index=ec.index)
for g in SAC:
    v=np.log2(ec[f'tpm_{g}']+1)
    zt[g]=(v-v.mean())/v.std(ddof=1)
ec['SAC_score']=zt.mean(1)
ec['BUB1_log2_TPM']=np.log2(ec['BUB1_TPM']+1)
ec['BUB1_log2_CPM']=np.log2(ec['BUB1_cpm']+1)
mg=burden.merge(ec.reset_index(),on='case',how='inner')
print('Matched expression/CNV cases',len(mg),'SAC genes scored',len(SAC))
for v in ['BUB1_log2_TPM','BUB1_log2_CPM','SAC_score']:
    print(v,'median',round(float(mg[v].median()),4),'IQR',np.round(mg[v].quantile([.25,.75]).values,4).tolist())
tests=[]
for v in ['BUB1_log2_TPM','BUB1_log2_CPM','SAC_score']:
    for b in ['fraction_alt','fraction_broad_alt','weighted_abs_log2']:
        pr=stats.pearsonr(mg[v],mg[b]); sr=stats.spearmanr(mg[v],mg[b])
        tests.append({'expression':v,'burden':b,'pearson_r':pr.statistic,'pearson_p':pr.pvalue,'spearman_r':sr.statistic,'spearman_p':sr.pvalue})
tt=pd.DataFrame(tests)
tt['spearman_q_BH']=multipletests(tt.spearman_p,method='fdr_bh')[1]
print('\nAssociations (BH over 18 Spearman tests)')
print(tt.to_string(index=False,float_format=lambda x: f'{x:.5g}'))
mg[['case','file_id','n_segments','fraction_alt','fraction_broad_alt','weighted_abs_log2','BUB1_TPM','BUB1_cpm','SAC_score']].to_csv('TCGA_MESO_RNA_CNV_matched.csv',index=False)
tt.to_csv('TCGA_MESO_RNA_CNV_correlations.csv',index=False)

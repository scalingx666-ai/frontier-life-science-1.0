"""Analyze raw per-sample GTEx v8 TPM values for MYH7."""
from __future__ import annotations
import json, statistics
from scipy.stats import mannwhitneyu
from common import DATA, PROOF, write_json

x=json.loads((DATA/'gtex_MYH7_expr_v8.json').read_text())['data']
tissues={}
for row in x:
    tissues[row['tissueSiteDetailId']]=row['data']
medians={t:statistics.median(v) for t,v in tissues.items()}
ranking=sorted(medians.items(),key=lambda kv:kv[1],reverse=True)
heart=[t for t in tissues if t.startswith('Heart_')]
cardiac=[v for t in heart for v in tissues[t]]
other=[v for t in tissues if t not in heart for v in tissues[t]]
stat,p=mannwhitneyu(cardiac,other,alternative='greater')
cardiac_median=statistics.median(cardiac); other_median=statistics.median(other)
result={
 'gencode_id':'ENSG00000092054.12','dataset':'gtex_v8','unit':'TPM',
 'tissues':len(tissues),'sample_TPM_values':sum(len(v) for v in tissues.values()),
 'heart_tissues':heart,'cardiac_samples':len(cardiac),'other_samples':len(other),
 'cardiac_median':cardiac_median,'other_median':other_median,'median_fold':cardiac_median/other_median,
 'mannwhitney_U':float(stat),'mannwhitney_p_one_sided':float(p),
 'top_10_tissue_medians':[{'tissue':t,'n':len(tissues[t]),'median_TPM':m} for t,m in ranking[:10]],
 'all_cardiac': {t:{'n':len(tissues[t]),'median_TPM':medians[t],'max_TPM':max(tissues[t])} for t in heart},
}
write_json('gtex_results.json',result)
print(json.dumps(result,indent=2))

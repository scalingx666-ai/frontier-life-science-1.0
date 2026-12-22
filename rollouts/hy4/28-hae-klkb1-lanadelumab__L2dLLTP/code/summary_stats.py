"""Final cross-checks and derived numbers used in the report."""
import numpy as np,pandas as pd
from scipy.stats import wilcoxon,poisson,fisher_exact
T='/app/analysis/tables'
# EPAR pharmacology numbers (raw measurements transcribed from assessment report page 20-21)
ki=0.125 # nM, human plasma kallikrein
panel=1000.0 # nM, >=1 uM for 20 related serine proteases
cmax=240.0 # nM, expected Cmax at 300 mg q2w
print('EPAR-derived: selectivity floor >=',panel/ki,'fold; Cmax/Ki =',cmax/ki,'fold; panel conc/Cmax =',panel/cmax)
for species,k in [('mouse',0.300),('rat',0.170),('cynomolgus',0.069),('rabbit',14.1)]:
    print('  orthologue',species,'Ki',k,'nM; fold vs human',k/ki)
pd.DataFrame([dict(metric='selectivity_floor_vs_Ki',value=panel/ki),
              dict(metric='Cmax_over_Ki',value=cmax/ki),
              dict(metric='panel_conc_over_Cmax',value=panel/cmax)]).to_csv(T+'/epar_derived.tsv',sep='\t',index=False)

# epitope identity vs overall identity (structure-based)
s=pd.read_csv(T+'/structural_selectivity.tsv',sep='\t'); s=s[s.gene!='KLKB1_control']
q=s.epitope_identity-s.overall_identity
print('\nepitope - domain identity per homolog:',dict(zip(s.gene,np.round(q,3))))
print('mean difference',q.mean(),'Wilcoxon one-sided (epitope more conserved)',wilcoxon(q,alternative='greater').pvalue)
# global-background expectations
N=4718227; H=551; p=H/N
g=pd.read_csv(T+'/clinvar_gene_counts.tsv',sep='\t')
g['expected_hae_under_global_background']=g.variants*p
g['poisson_p_at_least_observed']=[poisson.sf(h-1,e) for h,e in zip(g.hae_trait_variants,g.expected_hae_under_global_background)]
g.to_csv(T+'/clinvar_expectations.tsv',sep='\t',index=False)
print('\ncontrol genes with zero HAE variants: expected counts and P(X>=1)')
for gene in ['KLKB1','F11','F2','F10','PRSS1','C1R','PLAU','DAB2IP']:
    r=g[g.gene==gene].iloc[0]; e=r.expected_hae_under_global_background
    print(f'  {gene}: variants {r.variants:.0f} expected {e:.4f} P(>=1)={1-poisson.cdf(0,e):.4f}')
# gnomAD
c=pd.read_csv(T+'/gnomad_constraint.tsv',sep='\t')
k=c[(c.gene=='KLKB1')&(c.transcript.str.startswith('NM'))].iloc[0]
se=c[(c.gene=='SERPING1')&(c.transcript.str.startswith('NM'))].iloc[0]
print('\ngnomAD KLKB1 pLI',k['lof.pLI'],'LOEUF',k['lof.oe_ci.upper'],'obs/exp LoF',k['lof.obs'],k['lof.exp'])
print('gnomAD SERPING1 pLI',se['lof.pLI'],'LOEUF',se['lof.oe_ci.upper'],'obs/exp LoF',se['lof.obs'],se['lof.exp'])

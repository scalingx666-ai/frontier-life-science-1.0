"""Three summary figures generated from the computed tables."""
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
T='/app/analysis/tables'; F='/app/analysis/figures'
# 1 ClinVar enrichment
e=pd.read_csv(T+'/clinvar_global_enrichment.tsv',sep='\t').sort_values('odds_vs_all_ClinVar',ascending=False).head(16)
fig,ax=plt.subplots(figsize=(9,4.5))
cols=['#c0392b' if g in ['SERPING1','F12','KNG1','PLG','ANGPT1','CPN1'] else '#7f8c8d' for g in e.gene]
ax.bar(e.gene,np.log10(e.odds_vs_all_ClinVar.clip(lower=1e-3)),color=cols)
ax.axhline(0,color='k',lw=.8); ax.set_ylabel('log10 odds ratio vs all ClinVar'); ax.set_title('HAE-trait variant enrichment by gene (ClinVar)')
plt.xticks(rotation=60,ha='right'); plt.tight_layout(); plt.savefig(F+'/clinvar_enrichment.png',dpi=140); plt.close()
# 2 steric occlusion
b=pd.read_csv(T+'/blockade.tsv',sep='\t'); s=pd.read_csv(T+'/active_site_sasa.tsv',sep='\t')
fig,axs=plt.subplots(1,2,figsize=(10,4))
axs[0].bar(range(len(b)),b.fraction_SASA_occluded_by_Fab,color='#2980b9'); axs[0].set_xticks(range(len(b))); axs[0].set_xticklabels(b.structure)
axs[0].set_ylim(0,1); axs[0].set_ylabel('fraction of ligand SASA occluded by Fab'); axs[0].set_title('Active-site ligands vs Fab (superposed)')
axs[1].bar(s.region,s.fraction_occluded,color=['#c0392b','#95a5a6']); axs[1].set_ylim(0,1); axs[1].set_ylabel('fraction SASA occluded'); axs[1].set_title('KLKB1 cleft vs whole domain'); plt.setp(axs[1].get_xticklabels(),rotation=20,ha='right')
plt.tight_layout(); plt.savefig(F+'/steric_blockade.png',dpi=140); plt.close()
# 3 trial rates
t=pd.read_csv(T+'/trial_primary_rates.tsv',sep='\t')
lab=['Placebo']+[x.replace('Lanadelumab (DX-2930) ','').replace(' Every ','/') for x in t.arm]
v=[t.placebo_ls_mean.iloc[0]]+list(t.ls_mean); lo=[1.640]+list(t.ci_low); hi=[2.358]+list(t.ci_high)
fig,ax=plt.subplots(figsize=(8,4.2))
ax.bar(range(4),v,yerr=[np.array(v)-np.array(lo),np.array(hi)-np.array(v)],capsize=5,color=['#7f8c8d','#2980b9','#2980b9','#1f618d'])
ax.set_xticks(range(4)); ax.set_xticklabels(lab,rotation=15,ha='right'); ax.set_ylabel('LS mean attack rate (95% CI)')
ax.set_title('NCT02586805 primary endpoint'); plt.tight_layout(); plt.savefig(F+'/trial_rates.png',dpi=140); plt.close()
print('figures written')

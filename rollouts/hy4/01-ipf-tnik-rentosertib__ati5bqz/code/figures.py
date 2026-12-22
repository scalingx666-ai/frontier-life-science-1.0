import pandas as pd,numpy as np,matplotlib.pyplot as plt
T='/app/analysis/tables';F='/app/analysis/figures'
t=pd.read_csv(f'{T}/tnik_bulk_cohorts.csv',index_col=0)
best=t.loc[t.groupby('cohort')['t'].apply(lambda s:s.abs().idxmax())].copy()
best['short']=best.cohort.str.split(' ').str[0]
best['z']=np.sign(best.t)*np.abs(best.t)
plt.figure(figsize=(7,4))
y=np.arange(len(best))
plt.errorbar(best.lfc,y,xerr=1.96*np.abs(best.lfc/np.maximum(np.abs(best.t),1e-9)),fmt='o',capsize=3,color='#1f4e79')
plt.axvline(0,color='grey',ls='--');plt.yticks(y,best['short']);plt.xlabel('TNIK log2 fold change (IPF vs control)')
plt.title('TNIK mRNA in IPF lung: 7 independent cohorts (largest |t| probe each)')
plt.tight_layout();plt.savefig(f'{F}/tnik_bulk_forest.png',dpi=130);plt.close()
# ATP shift
atp=np.array([64,2000]);ic=np.array([14.7,257.2])
plt.figure(figsize=(6,4));plt.plot(atp,ic,'o-',color='#b22222',label='observed IC50')
Km=53.36;Ki=6.68
xx=np.linspace(0,2000,100);plt.plot(xx,Ki*(1+xx/Km),'--',color='#333',label=f'competitive fit Ki={Ki:.1f} nM, Km(ATP)={Km:.0f} uM')
plt.axhline(Ki,color='green',ls=':',label='noncompetitive prediction (IC50=Ki)')
plt.xscale('log');plt.yscale('log');plt.xticks([64,2000],[64,2000]);plt.xlabel('ATP (uM)');plt.ylabel('IC50 (nM)')
plt.title('Rentosertib inhibition of human TNIK: ATP-dependence');plt.legend(fontsize=8)
plt.tight_layout();plt.savefig(f'{F}/atp_shift.png',dpi=130);plt.close()
# activation score correlations
c=pd.read_csv(f'{T}/tnik_activation_score_correlations.csv');c=c[c['subset']=='IPF-only']
plt.figure(figsize=(7,4));y=np.arange(len(c))
plt.barh(y,c.r,color=['#b22222' if v<0 else '#1f4e79' for v in c.r]);plt.yticks(y,c.cohort);plt.axvline(0,color='k')
plt.xlabel('r(TNIK, fibroblast-activation score) within IPF samples');plt.title('Heterogeneous within-IPF co-expression')
plt.tight_layout();plt.savefig(f'{F}/activation_correlations.png',dpi=130);plt.close()
print('figures written')

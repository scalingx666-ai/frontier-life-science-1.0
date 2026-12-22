import json,numpy as np,pandas as pd
from scipy import stats
M=pd.read_pickle('lincs_matrix.pkl'); groups=json.load(open('lincs_groups.json'))
crmeta={x['signatureid']:x for x in json.load(open('signature_sets.json'))['crizotinib']}
nullmeta={x['signatureid']:x for x in json.load(open('signature_sets.json'))['null']}
qs={'GSE132903_ADvsND':'tables/gse132903_ADvsND.csv',
    'GSE125583_ADvsCtrl':'tables/gse125583_ADvsCtrl_fdr.csv',
    'GSE125050_ADvsCtrl_all':'tables/gse125050_ADvsCtrl_all.csv',
    'GSE125050_ADvsCtrl_astrocyte':'tables/gse125050_ADvsCtrl_astrocyte.csv',
    'GSE125050_ADvsCtrl_neuron':'tables/gse125050_ADvsCtrl_neuron.csv',
    'GSE106241_braak':'tables/gse106241_stage_ols.csv'}
def cmap_tau(sig,up,dn,idx):
    s=sig.values; order=np.argsort(-s); hit_up=np.isin(idx[order],list(up)); hit_dn=np.isin(idx[order],list(dn))
    w=np.abs(s[order]); w=w/w.sum()
    def es(hit):
        Nh=hit.sum(); N=len(hit)-Nh
        a=np.cumsum(hit*w)/max(np.sum(hit*w),1e-9); b=np.cumsum((~hit)/max(N,1))
        d=a-b; j=np.argmax(np.abs(d)); return d[j]
    return (es(hit_up)-es(hit_dn))
out=[]
for name,f in qs.items():
    Q=pd.read_csv(f,index_col=0)
    qcol='t' if 't' in Q.columns else Q.columns[0]
    shared=[g for g in M.index if g in Q.index]
    q=Q.loc[shared,qcol].astype(float).replace([np.inf,-np.inf],np.nan).fillna(0)
    # winsorize to reduce outlier effect
    q=q.clip(q.quantile(.02),q.quantile(.98))
    S=M.loc[shared]
    idx=np.array(shared)
    up=set(q.nlargest(150).index); dn=set(q.nsmallest(150).index)
    rows=[]
    for sid in S.columns:
        s=S[sid]
        rows.append({'sid':sid,'group':groups[sid],'r':stats.pearsonr(q.values,s.values)[0],
                     'rho':stats.spearmanr(q.values,s.values)[0],
                     'cos':float(np.dot(q.values,s.values)/(np.linalg.norm(q.values)*np.linalg.norm(s.values))),
                     'tau':cmap_tau(s,up,dn,idx),
                     'updn':s.loc[list(up)].mean()-s.loc[list(dn)].mean()})
    R=pd.DataFrame(rows).set_index('sid')
    cr=R[R.group=='crizotinib']; nu=R[R.group=='null']; kd=R[R.group=='gls_kd']
    # cell-line-matched null
    clines={crmeta[s]['cellline'] for s in cr.index}
    matched=[s for s in nu.index if nullmeta[s]['cellline'] in clines]
    nm=nu.loc[matched]
    for col in ['r','rho','cos','tau','updn']:
        o={'query':name,'metric':col,'n_shared':len(shared),
           'criz_mean':cr[col].mean(),'null_mean':nu[col].mean(),'matchednull_mean':nm[col].mean(),
           'kd_mean':kd[col].mean(),
           'mwu_p_criz_null':stats.mannwhitneyu(cr[col],nu[col]).pvalue,
           'mwu_p_criz_matched':stats.mannwhitneyu(cr[col],nm[col]).pvalue,
           'mwu_p_kd_null':stats.mannwhitneyu(kd[col],nu[col]).pvalue,
           'kde_pct_criz':(nu[col]<cr[col].mean()).mean(),
           'frac_criz_negative':(cr[col]<0).mean(),'frac_null_negative':(nu[col]<0).mean(),
           'best_criz':cr[col].idxmin(),'best_criz_value':cr[col].min()}
        out.append(o)
    # dose-response within crizotinib
    conc=[]; scores=[]
    for s in cr.index:
        c=crmeta[s]['concentration'].replace('uM','')
        try: conc.append(float(c)); scores.append(cr.loc[s,'tau'])
        except: pass
    print(name,'shared',len(shared),'dose n',len(conc),'Spearman(conc,tau)',stats.spearmanr(conc,scores),flush=True)
    R.to_csv(f'tables/reversal_{name}.csv')
O=pd.DataFrame(out);O.to_csv('tables/reversal_summary.csv',index=False)
print(O[['query','metric','criz_mean','null_mean','mwu_p_criz_null','mwu_p_criz_matched','kd_mean','frac_criz_negative']].round(4).to_string(index=False))

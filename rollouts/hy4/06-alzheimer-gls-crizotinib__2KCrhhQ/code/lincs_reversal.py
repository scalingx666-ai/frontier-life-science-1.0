import gzip,json,gzip as gz,glob,os
import numpy as np,pandas as pd
from scipy import stats
sets=json.load(open('signature_sets.json'))
files=glob.glob('ilincs_sig/*.json.gz')
genes=sorted({g for f in files[:1] for g,_,_ in json.load(gz.open(f,'rt'))})
print('landmark genes',len(genes))
# verify all files have same gene set/order
D={}; meta={}
for f in files:
    key=os.path.basename(f)[:-8]; grp,sid=key.split('__')
    rows=json.load(gz.open(f,'rt'))
    D[sid]=dict((r[0],r[1]) for r in rows)
    meta[sid]=grp
M=pd.DataFrame(D); genes=list(M.index); print('union genes',len(genes),'missing per sig',M.isna().sum().mean())
print('matrix',M.shape,'groups',pd.Series(meta).value_counts().to_dict())
M.to_pickle('lincs_matrix.pkl'); json.dump(meta,open('lincs_groups.json','w'))
res=pd.read_csv('tables/gse106241_stage_ols.csv',index_col=0)
shared=[g for g in genes if g in res.index]
print('shared genes with GSE106241',len(shared))
q=res.loc[shared,'t'].astype(float)
print('AD query t range',q.min(),q.max(),'GLS t',res.loc['GLS','t'] if 'GLS' in res.index else 'GLS not in 978')
up=q.nlargest(150).index.tolist(); dn=q.nsmallest(150).index.tolist()
print('top up',up[:12],'top down',dn[:12])

S=M.loc[shared]
def cmap_tau(sig,up,dn):
    r=sig.rank(pct=True)
    # weighted connectivity, simplified CMap: ES_up - ES_dn using rank-based signed statistic
    s=sig.values.copy(); n=len(s)
    order=np.argsort(-s)
    def es(gset):
        hit=np.isin(sig.index[order],gset)
        w=np.abs(s[order])
        Nh=hit.sum(); N=n-Nh
        sumhit=np.cumsum(hit*w/np.sum(hit*w) if hit.any() else 0)
        summiss=np.cumsum((~hit)/N)
        return sumhit[np.argmax(np.abs(sumhit-summiss))]-summiss[np.argmax(np.abs(sumhit-summiss))]
    return (es(up)-es(dn))/2

rows=[]
for sid in M.columns:
    s=S[sid]
    rows.append({'sid':sid,'group':meta[sid],
                 'pearson':stats.pearsonr(q.values,s.values)[0],
                 'spearman':stats.spearmanr(q.values,s.values)[0],
                 'cosine':float(np.dot(q.values,s.values)/(np.linalg.norm(q.values)*np.linalg.norm(s.values))),
                 'tau':cmap_tau(s,up,dn),
                 'top_up_mean':s.loc[up].mean(),'top_dn_mean':s.loc[dn].mean(),
                 'up_dn_diff':s.loc[up].mean()-s.loc[dn].mean()})
R=pd.DataFrame(rows).set_index('sid')
cr=R[R.group=='crizotinib']; nu=R[R.group=='null']; kd=R[R.group=='gls_kd']
R.to_csv('tables/lincs_reversal_scores.csv')
for col in ['pearson','spearman','cosine','tau','up_dn_diff']:
    print('\n===',col,'(negative = reversal of AD stage signature)')
    for name,d in [('crizotinib',cr),('null',nu),('GLS_KD',kd)]:
        print(name,'n',len(d),'mean',round(d[col].mean(),4),'median',round(d[col].median(),4),'sd',round(d[col].std(),4),'q10,q90',d[col].quantile([.1,.9]).round(4).tolist())
    print('MWU criz vs null',stats.mannwhitneyu(cr[col],nu[col],alternative='two-sided'),
          'empirical pct',round((nu[col]<cr[col].mean()).mean(),4))
    print('kd vs null MWU',stats.mannwhitneyu(kd[col],nu[col],alternative='two-sided'))
# GLS KD vs crizotinib concordance, matched cell lines
kds=json.load(open('gls_kd_meta.json')); crs=json.load(open('ilincs_crizo_meta.json'))
kmap={x['signatureid']:x['cellline'] for x in kds}; cmap={x['signatureid']:x['cellline'] for x in crs if x['libraryid']=='LIB_5'}
print('\n=== crizotinib vs GLS-KD signature correlation (all pairs)')
pairs=[]
for a in kd.index:
    for b in cr.index:
        pairs.append({'kd':a,'criz':b,'kd_cell':kmap.get(a),'criz_cell':cmap.get(b),
                      'r':stats.pearsonr(M[a],M[b])[0],'rho':stats.spearmanr(M[a],M[b])[0],
                      'same_cell':kmap.get(a)==cmap.get(b)})
P=pd.DataFrame(pairs); P.to_csv('tables/criz_vs_glskd_pairs.csv')
print('all pairs',len(P),'mean r',P.r.mean(),'median',P.r.median(),'frac r>0',(P.r>0).mean())
sm=P[P.same_cell]; print('same-cell pairs',len(sm),'mean r',sm.r.mean(),'median',sm.r.median(),'frac r>0',(sm.r>0).mean(),'cells',sm.kd_cell.unique())
# null baseline: correlations among random compound signatures and random same-cell criz pairs
rng=np.random.default_rng(7)
nullids=list(nu.index); nullgrp={x['signatureid']:x['cellline'] for x in json.load(open('signature_sets.json'))['null']}
nr=[]
for k in range(3000):
    a,b=rng.choice(nullids,2,replace=False); nr.append(stats.pearsonr(M[a],M[b])[0])
print('random compound-compound mean r',np.mean(nr),'sd',np.std(nr),'frac>0',np.mean(np.array(nr)>0))

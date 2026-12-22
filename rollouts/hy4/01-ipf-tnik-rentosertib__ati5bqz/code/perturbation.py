"""Controlled TNIK perturbations available as public raw expression matrices."""
import sys, gzip, numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0,'/app/analysis')
from parse_metadata import meta
from util_stats import ols_adjusted_coeffs
D='/app/data'
MARK=['COL1A1','COL1A2','COL3A1','FN1','ACTA2','CTHRC1','TAGLN','POSTN','LOX','TGFB1','SERPINE1','VIM','CDH1','SNAI1','SNAI2','TWIST1','CCN2','AXIN2','MYC','LEF1']

def table(g):
    rows=[]; begin=False
    with gzip.open(f'{D}/{g}_series_matrix.txt.gz','rt',errors='replace') as f:
        for line in f:
            if line.startswith('!series_matrix_table_begin'): begin=True; continue
            if line.startswith('!series_matrix_table_end'): break
            if begin: rows.append(line.rstrip('\n').split('\t'))
    df=pd.DataFrame(rows[1:],columns=[x.strip('"') for x in rows[0]]).set_index('ID_REF')
    df.index=[str(i).strip('"') for i in df.index]
    return df.apply(pd.to_numeric,errors='coerce')

def smeta(g):
    r=meta(f'{D}/{g}_series_matrix.txt.gz'); out=pd.DataFrame({'gsm':r['!Sample_geo_accession'][0],'title':r['!Sample_title'][0]})
    for row in r.get('!Sample_characteristics_ch1',[]):
        keys=[x.split(':')[0].strip() for x in row]; k=max(set(keys),key=keys.count)
        out[k]=[x.split(': ',1)[-1] for x in row]
    return out.set_index('gsm')

def sym(p):
    with gzip.open(f'{D}/{p}.annot.gz','rt',errors='replace') as f:
        for l in f:
            if l.startswith('!platform_table_begin'): break
        h=f.readline().rstrip('\n').split('\t'); rec=[]
        for l in f:
            if l.startswith('!platform_table_end'): break
            rec.append(l.rstrip('\n').split('\t'))
    a=pd.DataFrame(rec,columns=h); return pd.Series(a['Gene symbol'].values,index=a['ID'].astype(str).values)

print('=== GSE17623: siTNIK vs si-control under Wnt3A, dye-swap pairs, HEK293T')
X=table('GSE17623'); m=smeta('GSE17623'); s=sym('GPL4133'); X['symbol']=X.index.map(s)
print('  transfection / time / title:'); print(m[['title','transfection','induction time','induction agent']].to_string())
# orient dye swaps: sign-flip arrays whose title contains 'dye swap'
flip=np.array([-1 if 'dye swap' in t else 1 for t in m.loc[X.drop(columns=['symbol']).columns,'title']])
Y=X.drop(columns=['symbol']).mul(flip,axis=1)
sel7=[c for c in Y.columns if m.loc[c,'induction time']=='7 hours' and m.loc[c,'title'].startswith('siTNIK')]
case=[c for c in sel7 if m.loc[c,'transfection']=='si-TNIK']; ctrl=[c for c in sel7 if m.loc[c,'transfection']=='si-control']
print(f'  7h Wnt arrays: siTNIK n={len(case)}, si-control n={len(ctrl)}')
diff=Y[case].mean(1)-Y[ctrl].mean(1)
for gene in ['TNIK']+MARK:
    rows=X[X.symbol==gene]
    if len(rows): print(f'    {gene:8s} n_probes={len(rows):3d} mean log2(siTNIK/si-control)={diff[rows.index].mean():+.3f}, median={diff[rows.index].median():+.3f}')
print('  genome-wide percentile of mean TNIK effect:',round(100*(diff<diff[X[X.symbol=="TNIK"].index].mean()).mean(),2),'% (lower=more depleted)')

print('\n=== GSE95766: miRNA array, TGF-b1 +/- TNIK inhibitor NCB-0846 / control compound NCB-970')
X=table('GSE95766'); m=smeta('GSE95766')
print(m[['title','treated with']].to_string())
# sample order: DMSO, TGFb, TGFb+NCB-0846, TGFb+NCB-970
c=list(X.columns)
tgf=X[c[1]]-X[c[0]]; rev=X[c[2]]-X[c[1]]; ctlcomp=X[c[3]]-X[c[1]]
print(f'  n features={len(X)}; TGF-b1 vs DMSO: n |log2|>1 = {(tgf.abs()>1).sum()}, sd={tgf.std():.3f}')
print(f'  NCB-0846 (TNIK inhibitor) vs TGF-b1 alone: n |log2|>1 = {(rev.abs()>1).sum()}, sd={rev.std():.3f}')
print(f'  NCB-970 (control compound) vs TGF-b1 alone: n |log2|>1 = {(ctlcomp.abs()>1).sum()}, sd={ctlcomp.std():.3f}')
sig=tgf.abs()>1
print(f'  Pearson r(TGFb effect, NCB-0846 effect) over TGFb-responsive features (n={sig.sum()}): {stats.pearsonr(tgf[sig],rev[sig]).statistic:.3f}; reversal slope={np.polyfit(tgf[sig],rev[sig],1)[0]:.3f}')
print(f'  control compound NCB-970 slope={np.polyfit(tgf[sig],ctlcomp[sig],1)[0]:.3f}, r={stats.pearsonr(tgf[sig],ctlcomp[sig]).statistic:.3f}')

print('\n=== GSE95766 robust rank-based re-analysis (log2 of shifted intensities)')
V=X.clip(lower=X.min().min()+1e-6)
L=np.log2(V-V.min().min()+1)
tgf=L[c[1]]-L[c[0]]; rev=L[c[2]]-L[c[1]]; ctlcomp=L[c[3]]-L[c[1]]
meanint=L.mean(1)
keep=(meanint>np.quantile(meanint,0.5))
sig=keep&(tgf.abs()>1)
print(f'  features above median intensity={keep.sum()}; TGF-b1-responsive (|dlog2|>1)={sig.sum()}')
print(f'  Spearman rho(TGFb effect, NCB-0846 effect) all kept features={stats.spearmanr(tgf[keep],rev[keep]).statistic:.3f}; control compound={stats.spearmanr(tgf[keep],ctlcomp[keep]).statistic:.3f}')
for nm,v in [('NCB-0846',rev),('NCB-970',ctlcomp)]:
    frac=((np.sign(tgf[sig])!=np.sign(v[sig]))).mean()
    print(f'  {nm}: fraction of TGFb-responsive features reversed in sign={frac:.3f}; median |effect|={v[sig].abs().median():.3f} vs TGFb median |effect|={tgf[sig].abs().median():.3f}; median reduction |TGFb|-|TGFb+drug|=0 based on {(v[sig].abs()<tgf[sig].abs()).mean():.3f} fraction attenuated')
# permutation test on difference of reversal fractions
rng=np.random.default_rng(0)
obs=(np.sign(tgf[sig])!=np.sign(rev[sig])).mean()-(np.sign(tgf[sig])!=np.sign(ctlcomp[sig])).mean()
pool=np.concatenate([rev[sig].values,ctlcomp[sig].values]); n=len(rev[sig])
null=[]
for _ in range(2000):
    p=rng.permutation(pool); null.append((np.sign(tgf[sig].values)!=np.sign(p[:n])).mean()-(np.sign(tgf[sig].values)!=np.sign(p[n:])).mean())
print(f'  observed excess reversal (active - control)={obs:.3f}; permutation p={(np.array(null)>=obs).mean():.4g}')

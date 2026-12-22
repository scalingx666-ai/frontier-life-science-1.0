"""Rebuild disease-target support from public raw expression matrices."""
import gzip, os, sys
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as smf
sys.path.insert(0,'/app/analysis')
from parse_metadata import meta
from util_stats import corr_with_vector, ols_adjusted_coeffs

D='/app/data'; T='/app/analysis/tables'
os.makedirs(T,exist_ok=True)
MARKERS=['COL1A1','COL1A2','COL3A1','FN1','ACTA2','CTHRC1','TAGLN','MYL9','POSTN','LOX','TGFB1','SERPINE1']

def series_table(g):
    rows=[]; begin=False
    with gzip.open(f'{D}/{g}_series_matrix.txt.gz','rt',errors='replace') as f:
        for line in f:
            if line.startswith('!series_matrix_table_begin'): begin=True; continue
            if line.startswith('!series_matrix_table_end'): break
            if begin: rows.append(line.rstrip('\n').split('\t'))
    df=pd.DataFrame(rows[1:],columns=[x.strip('"') for x in rows[0]]).set_index('ID_REF')
    df.index=[str(i).strip('"') for i in df.index]
    return df.apply(pd.to_numeric,errors='coerce')

def gpl_symbol(p):
    with gzip.open(f'{D}/{p}.annot.gz','rt',errors='replace') as f:
        for l in f:
            if l.startswith('!platform_table_begin'): break
        header=f.readline().rstrip('\n').split('\t')
        recs=[]
        for l in f:
            if l.startswith('!platform_table_end'): break
            recs.append(l.rstrip('\n').split('\t'))
    a=pd.DataFrame(recs,columns=header)
    return pd.Series(a['Gene symbol'].values,index=a['ID'].astype(str).values)

def sample_meta(g):
    r=meta(f'{D}/{g}_series_matrix.txt.gz')
    gsm=r['!Sample_geo_accession'][0]
    out=pd.DataFrame({'gsm':gsm,'title':r['!Sample_title'][0]})
    for row in r.get('!Sample_characteristics_ch1',[]):
        keys=[x.split(':')[0].strip() for x in row]
        k=max(set(keys),key=keys.count)
        out[k]=[x.split(': ',1)[-1] for x in row]
    return out.set_index('gsm')

def welch(a,b):
    """a,b: DataFrames genes x samples"""
    t,p=stats.ttest_ind(a.values,b.values,axis=1,equal_var=False)
    lfc=a.values.mean(1)-b.values.mean(1)
    return pd.DataFrame({'lfc':lfc,'t':t,'p':p},index=a.index)

def bh(df):
    df['q']=multipletests(df.p.fillna(1),method='fdr_bh')[1]
    return df

def add_symbol(df, sym):
    df=df.copy(); df['symbol']=df.index.map(sym).fillna('')
    return df

def ranked(df, sym, label, meta_df=None):
    df=add_symbol(bh(df.copy()),sym)
    expressed=df[(df.p.notna())&(np.abs(df.lfc)<10)]
    tnik=df[df.symbol=='TNIK'].copy()
    tnik['cohort']=label
    print(f'\n### {label}: {len(expressed)} expressed probes, TNIK probes={len(tnik)}')
    print(tnik[['symbol','lfc','t','p','q']].to_string())
    for idx,row in tnik.iterrows():
        pct=100*(expressed.t<row.t).mean()
        print(f'  TNIK probe {idx}: genome-wide t percentile={pct:.2f}% (higher=more IPF-up)')
        tnik.loc[idx,'t_pct']=pct
    return df,tnik

results=[]; all_tnik=[]

# ---------- GSE53845, Agilent two-color log ratio ----------
g='GSE53845'; X=series_table(g); m=sample_meta(g); sym=gpl_symbol('GPL6480')
ipf=[c for c in X if m.loc[c,'diagnosis']=='IPF']; ctl=[c for c in X if m.loc[c,'diagnosis']=='control']
d,t=ranked(welch(X[ipf],X[ctl]),sym,'GSE53845 (40 IPF vs 8 control, Agilent 2-colour)')
all_tnik.append(t); results.append((d,t,m))
# severity proxy: diagnostic biopsy (early) vs transplant explant (end-stage), IPF only
bi=[c for c in ipf if m.loc[c,'source']=='biopsy']; tr=[c for c in ipf if m.loc[c,'source']=='transplant']
for r in t.index:
    a,b=X.loc[r,bi],X.loc[r,tr]
    print(f'  GSE53845 severity {r} ({sym.get(r)}): biopsy n={len(bi)} mean={a.mean():.3f}, transplant n={len(tr)} mean={b.mean():.3f}, diff={b.mean()-a.mean():.3f}, Welch p={stats.ttest_ind(a,b,equal_var=False).pvalue:.4g}')
# genome-wide coexpression with fibroblast-activation score, IPF samples only
zz=(X[ipf].sub(X[ipf].mean(1),axis=0)).div(X[ipf].std(1)+1e-9,axis=0)
score=zz.loc[[i for i in X.index if sym.get(i) in MARKERS]].mean()
cors=pd.Series(corr_with_vector(zz.values,score.values),index=zz.index)
for r in t.index:
    print(f'  GSE53845 coexpression {r}: r(TNIK, activation score)={cors[r]:.3f}, genome-wide percentile={(cors<cors[r]).mean()*100:.2f}% (n={len(ipf)} IPF samples)')
print('  marker-wise Spearman r with TNIK (A_24_P350576):')
print({s:round(stats.spearmanr(X.loc['A_24_P350576',ipf], X.loc[[k for k in X.index if sym.get(k)==s][0],ipf]).statistic,3) for s in MARKERS if any(sym.get(k)==s for k in X.index)})

# ---------- GSE110147, Affymetrix Gene ST, IPF/NSIP/mixed/normal ----------
g='GSE110147'; X=series_table(g); m=sample_meta(g); sym=gpl_symbol('GPL6244')
ipf=[c for c in X if m.loc[c,'disease state']=='Idiopathic pulmonary fibrosis']
ctl=[c for c in X if m.loc[c,'disease state']=='Normal control']
nsip=[c for c in X if m.loc[c,'disease state']=='Non-specific interstitial pneumonia']
d,t=ranked(welch(X[ipf],X[ctl]),sym,'GSE110147 (22 IPF vs 11 normal, HuGene-1.0-ST)')
all_tnik.append(t)
for r in t.index:
    print(f'  disease-control NSIP n={len(nsip)}: mean={X.loc[r,nsip].mean():.3f} vs IPF {X.loc[r,ipf].mean():.3f} vs normal {X.loc[r,ctl].mean():.3f}; IPF-vs-NSIP p={stats.ttest_ind(X.loc[r,ipf],X.loc[r,nsip],equal_var=False).pvalue:.4g}')

# ---------- GSE24206, early vs advanced IPF ----------
g='GSE24206'; X=series_table(g); m=sample_meta(g); sym=gpl_symbol('GPL570')
ipf=[c for c in X if m.loc[c,'phenotype']!='healthy']; ctl=[c for c in X if m.loc[c,'phenotype']=='healthy']
early=[c for c in ipf if m.loc[c,'phenotype'].startswith('early')]; adv=[c for c in ipf if m.loc[c,'phenotype'].startswith('advanced')]
d,t=ranked(welch(X[ipf],X[ctl]),sym,'GSE24206 (17 IPF samples/11 patients vs 6 normal, U133+2)')
all_tnik.append(t)
for r in t.index:
    a,b,c=X.loc[r,ctl],X.loc[r,early],X.loc[r,adv]
    print(f'  GSE24206 severity {r}: healthy={a.mean():.3f} (n={len(ctl)}), early={b.mean():.3f} (n={len(early)}), advanced={c.mean():.3f} (n={len(adv)}), advanced-early={c.mean()-b.mean():.3f}, Welch p={stats.ttest_ind(b,c,equal_var=False).pvalue:.4g}, Jonckheere-like Spearman vs ordinal stage rho={stats.spearmanr([0]*len(ctl)+[1]*len(early)+[2]*len(adv),pd.concat([a,b,c]).values).statistic:.3f} p={stats.spearmanr([0]*len(ctl)+[1]*len(early)+[2]*len(adv),pd.concat([a,b,c]).values).pvalue:.4g}')

# ---------- GSE92592, LTRC RNA-seq gene counts ----------
g='GSE92592'; m=sample_meta(g)
cnt=pd.read_csv(f'{D}/GSE92592_gene.counts.txt.gz',sep='\t',index_col=0)
cnt=cnt.loc[:,~cnt.columns.duplicated()]
sym2={i:i.split('.chr')[0].split('.')[0] for i in cnt.index}
lib=cnt.sum(); X=np.log2(cnt.div(lib,axis=1)*1e6+1)
X=X.replace([np.inf,-np.inf],np.nan).fillna(0); X=X[X.sum(1)>0]
ipf=[c for c in m.index if m.loc[c,'disease state']=='Idiopathic Pulmonary Fibrosis' and c in X.columns]
ctl=[c for c in m.index if m.loc[c,'disease state']=='Control' and c in X.columns]
# match by sample title
t2s=dict(zip(m.title,m.index)); cols=[c for c in X.columns]
X.columns=[t2s.get(c,c) for c in cols]
ipf=[c for c in X.columns if c in m.index and m.loc[c,'disease state']=='Idiopathic Pulmonary Fibrosis']
ctl=[c for c in X.columns if c in m.index and m.loc[c,'disease state']=='Control']
d,t=ranked(welch(X[ipf],X[ctl]),pd.Series(sym2),'GSE92592 (20 IPF vs 19 control, LTRC RNA-seq log2CPM)')
all_tnik.append(t)
print('  TNIK probe rows:',t.index.tolist())

# ---------- GSE134692, raw counts with IPF / ALI / normal and covariates ----------
g='GSE134692'
cnt=pd.read_csv(f'{D}/GSE134692_raw_counts.txt.gz',sep='\t',index_col=0)
ann=pd.read_csv(f'{D}/GSE134692_gene_annotation.txt.gz',sep='\t',index_col=0)
des=pd.read_csv(f'{D}/GSE134692_design.txt.gz',sep='\t',index_col=0)
des=des.loc[list(cnt.columns)]
sym3=ann['GeneName']
lib=cnt.sum(); X=np.log2(cnt.div(lib,axis=1)*1e6+1)
X=X.replace([np.inf,-np.inf],np.nan).fillna(0); X=X[X.sum(1)>0]
groups={k:[c for c in X.columns if des.loc[c,'DiseaseStatus']==k] for k in ['IPF','Normal','ALI']}
print('\nGSE134692 group sizes:',{k:len(v) for k,v in groups.items()})
d,t=ranked(welch(X[groups['IPF']],X[groups['Normal']]),sym3,'GSE134692 (IPF vs normal, RNA-seq log2CPM)')
all_tnik.append(t)
r=t.index[0]
y=X.loc[r].rename('expr'); dd=des[['DiseaseStatus','Batch','Age','gender','tobacco','sex']].copy()
dd['Age']=pd.to_numeric(dd.Age,errors='coerce'); dd=dd.join(y)
dd['ipf']=(dd.DiseaseStatus=='IPF').astype(int); dd['ali']=(dd.DiseaseStatus=='ALI').astype(int)
for form in ['expr ~ ipf + ali','expr ~ ipf + ali + C(Batch) + Age + C(sex) + C(tobacco)']:
    fit=smf.ols(form,data=dd.dropna()).fit()
    print(f'  OLS {form}: n={int(fit.nobs)}, beta_IPF={fit.params["ipf"]:.3f}, se={fit.bse["ipf"]:.3f}, t={fit.tvalues["ipf"]:.2f}, p={fit.pvalues["ipf"]:.4g}, beta_ALI={fit.params["ali"]:.3f}, p_ALI={fit.pvalues["ali"]:.4g}')
# genome-wide adjusted model (IPF vs Normal + covariates)
Z=X[groups['IPF']+groups['Normal']].copy()
dv=des.loc[Z.columns]
dat={'ipf':np.array([1 if x=='IPF' else 0 for x in dv.DiseaseStatus]),'batch':dv.Batch.values.astype(float),'age':pd.to_numeric(dv.Age,errors='coerce').fillna(dv.Age.median()).values}
coef,tt,pv=ols_adjusted_coeffs(Z.values,dat['ipf'],[dat['batch'],dat['age']])
print(f'  covariate-adjusted genome-wide: TNIK beta={coef[list(Z.index).index(r)]:.3f}, p={pv[list(Z.index).index(r)]:.4g}, percentile of beta={(coef<coef[list(Z.index).index(r)]).mean()*100:.2f}%')
# activation score correlation, IPF subset
zz=Z[groups['IPF']].sub(Z[groups['IPF']].mean(1),axis=0).div(Z[groups['IPF']].std(1)+1e-9,axis=0)
sc=zz.loc[[i for i in Z.index if sym3.get(i) in MARKERS]].mean()
cors=pd.Series(corr_with_vector(zz.values,sc.values),index=zz.index)
print(f'  GSE134692 r(TNIK, activation score) across {len(groups["IPF"])} IPF samples = {cors[r]:.3f}, genome-wide percentile={(cors<cors[r]).mean()*100:.2f}%')

# ---------- GSE124685, 84-sample multi-region FPKM ----------
F=pd.read_csv(f'{D}/GSE124685_FPKM_Matrix_84_samples.txt.gz',sep='\t')
F=F[F.gene_short_name.notna()]
F=F.drop_duplicates('gene_short_name').set_index('gene_short_name')
fpm=F.loc[:,[c for c in F.columns if c.startswith('GSM')]].apply(pd.to_numeric,errors='coerce')
X=np.log2(fpm+1)
mm=sample_meta('GSE124685')
ipf=[c for c in X.columns if mm.loc[c,'disease state']=='IPF']; ctl=[c for c in X.columns if mm.loc[c,'disease state']=='healthy donor']
print(f'\nGSE124685 group sizes: IPF regions={len(ipf)}, healthy={len(ctl)}')
d,t=ranked(welch(X[ipf],X[ctl]),pd.Series({k:k for k in X.index}),'GSE124685 (multi-region IPF vs healthy donor, FPKM)')
all_tnik.append(t)
zz=X[ipf].sub(X[ipf].mean(1),axis=0).div(X[ipf].std(1)+1e-9,axis=0)
sc=zz.loc[[i for i in X.index if i in MARKERS]].mean()
cors=pd.Series(corr_with_vector(zz.values,sc.values),index=zz.index)
r=t.index[0]
print(f'  GSE124685 r(TNIK, activation score) across {len(ipf)} IPF regions = {cors[r]:.3f}, genome-wide percentile={(cors<cors[r]).mean()*100:.2f}%')
# patient random effect (sample title = patient.core)
pat=mm.loc[ipf+ctl,'title'].str.split('.').str[0]
dd=pd.DataFrame({'y':X.loc[r,ipf+ctl].values,'ipf':[1 if c in ipf else 0 for c in ipf+ctl],'pat':pat.values})
mix=smf.mixedlm('y ~ ipf',dd,groups=dd['pat']).fit()
print(f'  mixed model (patient random intercept): beta_IPF={mix.params["ipf"]:.3f}, se={mix.bse["ipf"]:.3f}, p={mix.pvalues["ipf"]:.4g}, n={len(dd)}, patients={pat.nunique()}')

# ---------- GSE150910, IPF vs control vs chronic HP ----------
cnt=pd.read_csv(f'{D}/GSE150910_gene-level_count_file.csv.gz',index_col=0)
lib=cnt.sum(); X=np.log2(cnt.div(lib,axis=1)*1e6+1); X=X.replace([np.inf,-np.inf],np.nan).fillna(0); X=X[X.sum(1)>0]
grp=['ipf' if c.startswith('ipf_') else ('control' if c.startswith('control_') else 'chp') for c in X.columns]
ipf=[c for c,k in zip(X.columns,grp) if k=='ipf']; ctl=[c for c,k in zip(X.columns,grp) if k=='control']; chp=[c for c,k in zip(X.columns,grp) if k=='chp']
print(f'\nGSE150910 group sizes: IPF={len(ipf)}, control={len(ctl)}, chronic HP={len(chp)}')
d,t=ranked(welch(X[ipf],X[ctl]),pd.Series({k:k for k in X.index}),'GSE150910 (IPF vs control, gene counts log2CPM)')
all_tnik.append(t)

# ---------- meta-analysis ----------
tab=pd.concat(all_tnik)
tab.to_csv(f'{T}/tnik_bulk_cohorts.csv')
print('\n=== Combined TNIK effect directions ===')
print(tab[['cohort','lfc','t','p','q','t_pct']].to_string())
# Stouffer weighted by sqrt(n) using best (largest |t|) probe per cohort
best=tab.loc[tab.groupby('cohort')['t'].apply(lambda s: s.abs().idxmax())]
z=stats.norm.isf(best.p/2)*np.sign(best.t)
w=np.sqrt([40,22,17,20,len(groups['IPF']),len(ipf),len(ipf)][:len(best)]) if False else np.ones(len(best))
print(f'  equal-weight Stouffer z={np.sum(z*w)/np.sqrt(np.sum(w**2)):.3f}, p={2*stats.norm.sf(abs(np.sum(z*w)/np.sqrt(np.sum(w**2)))):.3g}')

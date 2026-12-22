"""Cross-cohort test: does TNIK track a fibroblast-activation transcriptional score?"""
import sys, gzip, os, numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0,'/app/analysis')
from parse_metadata import meta
from util_stats import corr_with_vector
import statsmodels.formula.api as smf
D='/app/data'; T='/app/analysis/tables'; os.makedirs(T,exist_ok=True)
MARK=['COL1A1','COL1A2','COL3A1','FN1','ACTA2','CTHRC1','TAGLN','MYL9','POSTN','LOX','TGFB1','SERPINE1']
def table(g):
    rows=[];b=False
    with gzip.open(f'{D}/{g}_series_matrix.txt.gz','rt',errors='replace') as f:
        for l in f:
            if l.startswith('!series_matrix_table_begin'): b=True; continue
            if l.startswith('!series_matrix_table_end'): break
            if b: rows.append(l.rstrip('\n').split('\t'))
    df=pd.DataFrame(rows[1:],columns=[x.strip('"') for x in rows[0]]).set_index('ID_REF')
    df.index=[str(i).strip('"') for i in df.index]
    return df.apply(pd.to_numeric,errors='coerce')
def sym(p):
    with gzip.open(f'{D}/{p}.annot.gz','rt',errors='replace') as f:
        for l in f:
            if l.startswith('!platform_table_begin'): break
        h=f.readline().rstrip('\n').split('\t'); rec=[]
        for l in f:
            if l.startswith('!platform_table_end'): break
            rec.append(l.rstrip('\n').split('\t'))
    a=pd.DataFrame(rec,columns=h); return pd.Series(a['Gene symbol'].values,index=a['ID'].astype(str).values)
def smeta(g):
    r=meta(f'{D}/{g}_series_matrix.txt.gz'); out=pd.DataFrame({'gsm':r['!Sample_geo_accession'][0],'title':r['!Sample_title'][0]})
    for row in r.get('!Sample_characteristics_ch1',[]):
        keys=[x.split(':')[0].strip() for x in row]; k=max(set(keys),key=keys.count)
        out[k]=[x.split(': ',1)[-1] for x in row]
    return out.set_index('gsm')
def score_and_r(X,s,label,probes,ipf=None,ctl=None):
    X=X.replace([np.inf,-np.inf],np.nan).fillna(0)
    zz=X.sub(X.mean(1),axis=0).div(X.std(1)+1e-9,axis=0)
    mk=[i for i in X.index if s.get(i) in MARK]
    sc=zz.loc[mk].mean()
    cors=pd.Series(corr_with_vector(zz.values,sc.values),index=zz.index)
    rows=[]
    for p in probes:
        rows.append((label,p,'all',len(X.columns),cors[p],(cors<cors[p]).mean(),stats.pearsonr(X.loc[p],sc).pvalue))
        if ipf is not None and len(ipf)>5:
            z=X[ipf].sub(X[ipf].mean(1),axis=0).div(X[ipf].std(1)+1e-9,axis=0)
            sc2=z.loc[mk].mean(); c2=pd.Series(corr_with_vector(z.values,sc2.values),index=z.index)
            rows.append((label,p,'IPF-only',len(ipf),c2[p],(c2<c2[p]).mean(),stats.pearsonr(X.loc[p,ipf],sc2).pvalue))
    return rows,sc

rows=[]
# GSE53845
X=table('GSE53845');m=smeta('GSE53845');s=sym('GPL6480')
ipf=[c for c in X if m.loc[c,'diagnosis']=='IPF'];ctl=[c for c in X if m.loc[c,'diagnosis']=='control']
r,sc=score_and_r(X,s,'GSE53845',['A_24_P350576','A_23_P135568'],ipf);rows+=r
# GSE110147
X=table('GSE110147');m=smeta('GSE110147');s=sym('GPL6244')
ipf=[c for c in X if m.loc[c,'disease state']=='Idiopathic pulmonary fibrosis']
r,sc=score_and_r(X,s,'GSE110147',['8092095'],ipf);rows+=r
# GSE24206
X=table('GSE24206');m=smeta('GSE24206');s=sym('GPL570')
ipf=[c for c in X if m.loc[c,'phenotype']!='healthy']
r,sc=score_and_r(X,s,'GSE24206',['213109_at','211828_s_at'],ipf);rows+=r
# GSE92592
cnt=pd.read_csv(f'{D}/GSE92592_gene.counts.txt.gz',sep='\t',index_col=0); lib=cnt.sum()
X=np.log2(cnt.div(lib,axis=1)*1e6+1); s2={i:i.split('.chr')[0].split('.')[0] for i in X.index}
t2s=dict(zip(smeta('GSE92592').title,smeta('GSE92592').index)); X.columns=[t2s.get(c,c) for c in X.columns]
mm=smeta('GSE92592'); ipf=[c for c in X.columns if c in mm.index and mm.loc[c,'disease state']=='Idiopathic Pulmonary Fibrosis']
r,sc=score_and_r(X,s2,'GSE92592',['TNIK.chr3'],ipf);rows+=r
# GSE134692
cnt=pd.read_csv(f'{D}/GSE134692_raw_counts.txt.gz',sep='\t',index_col=0)
ann=pd.read_csv(f'{D}/GSE134692_gene_annotation.txt.gz',sep='\t',index_col=0); des=pd.read_csv(f'{D}/GSE134692_design.txt.gz',sep='\t',index_col=0)
X=np.log2(cnt.div(cnt.sum(),axis=1)*1e6+1)
ipf=[c for c in X if des.loc[c,'DiseaseStatus']=='IPF']
r,sc=score_and_r(X,ann.GeneName.to_dict(),'GSE134692',['ENSG00000154310'],ipf);rows+=r
# GSE124685
F=pd.read_csv(f'{D}/GSE124685_FPKM_Matrix_84_samples.txt.gz',sep='\t');F=F.drop_duplicates('gene_short_name').set_index('gene_short_name')
X=np.log2(F.loc[:,[c for c in F.columns if c.startswith('GSM')]].apply(pd.to_numeric,errors='coerce')+1)
mm=smeta('GSE124685');ipf=[c for c in X.columns if mm.loc[c,'disease state']=='IPF']
r,sc=score_and_r(X,{k:k for k in X.index},'GSE124685',['TNIK'],ipf);rows+=r
# GSE150910
cnt=pd.read_csv(f'{D}/GSE150910_gene-level_count_file.csv.gz',index_col=0);X=np.log2(cnt.div(cnt.sum(),axis=1)*1e6+1)
ipf=[c for c in X.columns if c.startswith('ipf_')]+[c for c in X.columns if c.startswith('control_')]
r,sc=score_and_r(X,{k:k for k in X.index},'GSE150910',['TNIK'],[c for c in X.columns if c.startswith('ipf_')]);rows+=r

df=pd.DataFrame(rows,columns=['cohort','probe','subset','n','r','pct','p'])
df.to_csv(f'{T}/tnik_activation_score_correlations.csv',index=False)
print(df.to_string(index=False))
for sub,g in df.groupby('subset'):
    z=np.arctanh(g.r.values); w=g.n.values-3
    mz=np.sum(w*z)/np.sum(w); se=1/np.sqrt(np.sum(w))
    print(f'\n=== {sub}: {len(g)} estimates, fixed-effect Fisher-z pooled r={np.tanh(mz):.3f}, 95%CI=({np.tanh(mz-1.96*se):.3f},{np.tanh(mz+1.96*se):.3f}), z={mz/se:.2f}')
    Q=np.sum(w*(z-mz)**2); print(f'  heterogeneity Q={Q:.2f} (df={len(g)-1}), p={stats.chi2.sf(Q,len(g)-1):.3g}; range r {g.r.min():.3f} to {g.r.max():.3f}')

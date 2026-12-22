"""DepMap 24Q2 + PRISM Repurposing 24Q2: is ERBB2 amplification a selective dependency?
Uses raw gene-effect, absolute CN, TPM expression and log2-viability matrices.
"""
import json, numpy as np, pandas as pd
from scipy import stats
D='/app/data/'; OUT='/app/analysis/outputs/'
res={}

def gene_cols(df):
    return [c.split(' (')[0] for c in df.columns]
def uniq(df):
    df.columns=gene_cols(df); return df.loc[:,~df.columns.duplicated()].astype(np.float32)

model=pd.read_csv(D+'Model.csv',index_col=0)
breast=model[model.OncotreeLineage=='Breast'].index
print('loading matrices...',flush=True)
CN=uniq(pd.read_csv(D+'OmicsAbsoluteCNGene.csv',index_col=0))
EX=uniq(pd.read_csv(D+'OmicsExpressionProteinCodingGenesTPMLogp1.csv',index_col=0))
GE=uniq(pd.read_csv(D+'CRISPRGeneEffect.csv',index_col=0))
PR=pd.read_csv(D+'Repurposing_Primary_Data_Matrix.csv',index_col=0)
comp=pd.read_csv(D+'Repurposing_Compound_List.csv')
common_ess=set(pd.read_csv(D+'AchillesCommonEssentialControls.csv')['Gene'].str.split(' \(').str[0]) if __import__('os').path.exists(D+'AchillesCommonEssentialControls.csv') else set()
noness=set(pd.read_csv(D+'AchillesNonessentialControls.csv')['Gene'].str.split(' \(').str[0])
print('shapes',CN.shape,EX.shape,GE.shape,PR.shape,flush=True)
res['shapes']={'CN':list(CN.shape),'EX':list(EX.shape),'GE':list(GE.shape),'PRISM':list(PR.shape)}

# common breast models with all molecular layers
idx=sorted(set(breast)&set(CN.index)&set(EX.index)&set(GE.index))
cn=CN.loc[idx,'ERBB2'].astype(float); ex=EX.loc[idx,'ERBB2'].astype(float); ge=GE.loc[idx,'ERBB2'].astype(float)
res['n_breast_with_all_layers']=len(idx)
res['cn_expr']={'spearman_rho':float(stats.spearmanr(cn,ex).statistic),'p':float(stats.spearmanr(cn,ex).pvalue),
   'pearson_log2CN_r':float(stats.pearsonr(np.log2(cn/2),ex).statistic),'p_pearson':float(stats.pearsonr(np.log2(cn/2),ex).pvalue)}
# orthogonal subtype annotation check
legacy=model.loc[idx,'LegacyMolecularSubtype'].fillna('')
lab=legacy.str.contains('HER2_amp')
res['legacy_HER2amp_n']=int(lab.sum())

def groups(threshold):
    return cn>=threshold, cn<threshold
for th in [6,8,10,20]:
    a,n=groups(th)
    if a.sum()<3: continue
    u=stats.mannwhitneyu(ge[a],ge[n],alternative='less')
    res.setdefault('dependency_by_CN_threshold',{})[f'CN>={th}']={
      'n_amp':int(a.sum()),'n_nonamp':int(n.sum()),
      'median_GE_amp':float(ge[a].median()),'median_GE_nonamp':float(ge[n].median()),
      'mean_GE_amp':float(ge[a].mean()),'mean_GE_nonamp':float(ge[n].mean()),
      'p':float(u.pvalue),'auc_amp_more_negative':float(1-u.statistic/(a.sum()*n.sum())),
      'frac_amp_GE_lt_-0.5':float((ge[a]<-0.5).mean()),'frac_nonamp_GE_lt_-0.5':float((ge[n]<-0.5).mean()),
      'frac_amp_GE_lt_-1':float((ge[a]<-1).mean()),'frac_nonamp_GE_lt_-1':float((ge[n]<-1).mean()),
      'agrees_with_legacy_HER2amp':int(((a==lab)&lab.notna()).sum()),'legacy_amp_with_CN_amp':int((a&lab).sum()),'legacy_amp_total':int(lab.sum()),
      'median_expr_amp':float(ex[a].median()),'median_expr_nonamp':float(ex[n].median())}
amp,nonamp=groups(8)

# calibration: common essential / nonessential control gene sets
ces=sorted(common_ess&set(GE.columns)); nes=sorted(noness&set(GE.columns))
res['control_gene_sets']={'n_common_essential':len(ces),'n_nonessential':len(nes),
  'median_GE_common_essential':float(np.nanmedian(GE.loc[idx,ces].values)),
  'median_GE_nonessential':float(np.nanmedian(GE.loc[idx,nes].values)),
  'median_GE_common_essential_amp':float(np.nanmedian(GE.loc[cn[amp].index,ces].values)),
  'median_GE_nonessential_amp':float(np.nanmedian(GE.loc[cn[amp].index,nes].values))}

# per-line gene-wide specificity of ERBB2 dependency and CN-bias control
shared=sorted(set(CN.columns)&set(GE.columns))
line_rows=[]
for m in cn[amp].index:
    g=GE.loc[m,shared].astype(float); c=CN.loc[m,shared].astype(float)
    ok=(g.notna()&c.notna()&(c>0)).values
    genes=[x for x,o in zip(shared,ok) if o]
    g=g.values[ok]; c=np.log2(c.values[ok]/2)
    if 'ERBB2' not in genes: continue
    j=genes.index('ERBB2')
    pct=float((g<g[j]).mean())
    slope,inter,r,pv,se=stats.linregress(c,g)
    pred=inter+slope*c[j]
    resid=g-(inter+slope*c)
    er=float(g[j]-pred)
    line_rows.append({'ModelID':m,'ERBB2_CN':float(cn[m]),'ERBB2_expr':float(ex[m]),'ERBB2_GE':float(ge[m]),
      'n_genes':len(genes),'ERBB2_GE_percentile_more_essential':pct,'CN_GE_slope':float(slope),'CN_GE_r':float(r),
      'ERBB2_residual_GE':er,'ERBB2_residual_z':float((er-np.mean(resid))/np.std(resid))})
amp_lines=pd.DataFrame(line_rows)
amp_lines.to_csv(OUT+'depmap_amplified_breast_lines.csv',index=False)
res['amplified_lines']={'n':len(amp_lines),'median_ERBB2_GE_percentile_more_essential':float(amp_lines.ERBB2_GE_percentile_more_essential.median()),
  'median_CN_GE_slope':float(amp_lines.CN_GE_slope.median()),'median_CN_GE_r':float(amp_lines.CN_GE_r.median()),
  'median_ERBB2_residual_GE':float(amp_lines.ERBB2_residual_GE.median()),
  'median_ERBB2_residual_z':float(amp_lines.ERBB2_residual_z.median()),
  'n_residual_z_lt_-2':int((amp_lines.ERBB2_residual_z<-2).sum()),
  'models':amp_lines.set_index('ModelID').ERBB2_GE.round(3).to_dict()}
# compare ERBB2 with other receptors / amplicon neighbours
res['gene_GE_amp_vs_nonamp']={}
for g in ['ERBB2','EGFR','ERBB3','ERBB4','GRB7','STARD3','PGAP3','MIEN1','MET','KRAS','MYC','RPL23','PSMD3']:
    if g in GE.columns:
        v=GE.loc[idx,g].astype(float); u=stats.mannwhitneyu(v[amp],v[nonamp],alternative='less')
        res['gene_GE_amp_vs_nonamp'][g]={'median_amp':float(v[amp].median()),'median_nonamp':float(v[nonamp].median()),
          'delta':float(v[amp].median()-v[nonamp].median()),'p':float(u.pvalue)}

# pan-cancer CRISPR dependency by amplification status (larger n)
pan_idx=sorted(set(CN.index)&set(GE.index))
pc=CN.loc[pan_idx,'ERBB2'].astype(float); pg=GE.loc[pan_idx,'ERBB2'].astype(float)
pa=(pc>=8); pn=(pc<8)
u=stats.mannwhitneyu(pg[pa],pg[pn],alternative='less')
res['pan_cancer_dependency']={'n_lines':len(pan_idx),'n_amp':int(pa.sum()),'median_GE_amp':float(pg[pa].median()),
 'median_GE_nonamp':float(pg[pn].median()),'p':float(u.pvalue),'auc':float(1-u.statistic/(pa.sum()*pn.sum())),
 'spearman_CN_GE':float(stats.spearmanr(pc,pg,nan_policy='omit').statistic),
 'frac_amp_lt_-0.5':float((pg[pa]<-0.5).mean()),'frac_nonamp_lt_-0.5':float((pg[pn]<-0.5).mean())}

# PRISM compound matrix (log2 fold change in viability, negative = killing)
cn_all=CN['ERBB2'] if 'ERBB2' in CN.columns else None
pr_cols=set(PR.columns)&set(CN.index)&set(model.index)
br_pr=sorted(set(pr_cols)&set(breast))
cp=dict(zip(comp['IDs'].str.extract(r'(BRD:[^;]+)')[0].dropna(),comp['Drug.Name']))
cp.update({k:v for k,v in zip(comp['IDs'],comp['Drug.Name']) if k in PR.index})
pr_names={r:(cp.get(r,r)) for r in PR.index}
res['prism']={'n_lines':len(pr_cols),'n_breast_lines':len(br_pr),'n_compounds':PR.shape[0]}
amp_pr=cn_all.reindex(br_pr)>=8
amp_pr=amp_pr.fillna(False)
res['prism']['n_breast_amp']=int(amp_pr.sum()); res['prism']['n_breast_nonamp']=int((~amp_pr).sum())

def compound_stats(row,lines,ampl):
    v=pd.to_numeric(row.reindex(lines),errors='coerce')
    ok=v.notna()&ampl.notna(); v=v[ok]; a=ampl[ok]
    if a.sum()<3 or (~a).sum()<5: return None
    cc=cn_all.reindex(v.index)
    u=stats.mannwhitneyu(v[a],v[~a],alternative='less')
    return {'name':pr_names.get(row.name,row.name),'n':int(len(v)),'n_amp':int(a.sum()),
      'median_LFC_amp':float(v[a].median()),'median_LFC_nonamp':float(v[~a].median()),
      'delta_LFC':float(v[a].median()-v[~a].median()),'p':float(u.pvalue),
      'auc_amp_more_sensitive':float(1-u.statistic/(a.sum()*(~a).sum())),
      'spearman_LFC_vs_CN':float(stats.spearmanr(v,cc).statistic) if len(v)>5 else np.nan,
      'spearman_LFC_vs_GE':float(stats.spearmanr(v.values,GE['ERBB2'].reindex(v.index).values,nan_policy='omit').statistic) if len(v)>5 else np.nan}
rows=[]
for r in PR.index:
    s=compound_stats(PR.loc[r],br_pr,amp_pr.reindex(br_pr))
    if s: rows.append(dict(compound=r,**s))
allc=pd.DataFrame(rows)
allc.to_csv(OUT+'prism_breast_compound_stats.csv',index=False)
res['prism']['n_compounds_tested']=len(allc)
res['prism']['median_auc_all_compounds']=float(allc.auc_amp_more_sensitive.median())
her2=['LAPATINIB','TUCATINIB','NERATINIB','AFATINIB']
out={}
for name in her2+['BORTEZOMIB','GEFITINIB','ERLOTINIB','PALBOCICLIB','DOXORUBICIN','SELUMETINIB','OLAPARIB','STAUROSPORINE']:
    sel=allc[allc.name.str.upper()==name]
    if len(sel):
        r=sel.iloc[0].to_dict()
        r['percentile_auc_among_all_compounds']=float((allc.auc_amp_more_sensitive<r['auc_amp_more_sensitive']).mean()*100)
        r['percentile_delta_LFC']=float((allc.delta_LFC>r['delta_LFC']).mean()*100)
        out[name]=r
res['prism']['selected_compounds']=out
res['prism']['top10_selectivity_by_auc']=allc.nlargest(10,'auc_amp_more_sensitive')[['name','auc_amp_more_sensitive','delta_LFC','p','spearman_LFC_vs_CN']].round(4).to_dict('records')
# pan-cancer: amplified lines of any lineage vs non-amplified
all_lines=sorted(set(PR.columns)&set(CN.index))
amp_pan=(cn_all.reindex(all_lines)>=8).fillna(False)
res['prism']['pan_cancer']={'n_lines':len(all_lines),'n_amp':int(amp_pan.sum())}
for name in her2:
    sel=allc[allc.name.str.upper()==name]
    if len(sel):
        s=compound_stats(PR.loc[sel.iloc[0].compound],all_lines,amp_pan.reindex(all_lines))
        res['prism'].setdefault('pan_cancer_compounds',{})[name]=s

json.dump(res,open(OUT+'depmap_her2.json','w'),indent=2,default=float)
for k,v in res.items(): print(k, str(v)[:1400])

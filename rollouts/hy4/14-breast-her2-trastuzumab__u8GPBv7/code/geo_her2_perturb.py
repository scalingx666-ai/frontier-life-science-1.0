"""Trastuzumab engagement: transcriptomic perturbations from raw GEO count matrices.
Controls: untreated split-half, label permutations, biosimilar-vs-reference,
independent cell lines, independent HER2 TKI (if available), TCGA-derived proliferation signature.
"""
import json, gzip, warnings
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings('ignore')
D='/app/data/'; OUT='/app/analysis/outputs/'
res={}; sig={}

def norm_log(counts):
    c=counts.astype(float).replace([np.inf,-np.inf],np.nan).fillna(0)
    pos=(c>0).all(axis=1)
    geo=np.exp(np.log(c[pos]+1e-9).mean(axis=1))
    sf=(c[pos].div(geo,axis=0)).median(axis=0)
    sf=sf.replace(0,np.nan).fillna(1)
    return np.log2(c.div(sf,axis=1)+1)

def de(L,a,b):
    x=L[a].values; y=L[b].values
    t,p=stats.ttest_ind(x,y,axis=1,equal_var=False)
    p=np.nan_to_num(p,nan=1.0)
    q=multipletests(p,method='fdr_bh')[1]
    return pd.DataFrame({'lfc':x.mean(axis=1)-y.mean(axis=1),'p':p,'q':q},index=L.index)

def summarize(name,L,treat,ctrl,extra_ctrl=None):
    dd=de(L,treat,ctrl)
    n05=int((dd.q<0.05).sum()); n01=int((dd.q<0.01).sum())
    nfc=int(((dd.q<0.05)&(dd.lfc.abs()>=np.log2(1.25))).sum())
    r={'n_genes':len(dd),'n_treat':len(treat),'n_ctrl':len(ctrl),'DE_q<0.05':n05,'DE_q<0.01':n01,
       'DE_q<0.05_|FC|>=1.25':nfc,'median_abs_lfc':float(dd.lfc.abs().median()),
       'sd_lfc':float(dd.lfc.std()),'ERBB2_lfc':float(dd.lfc.get('ERBB2',np.nan))}
    # untreated split-half null (if >=4 controls)
    if len(ctrl)>=4:
        h=len(ctrl)//2; n=de(L,ctrl[:h],ctrl[h:]); r['n_DE_control_split_half']=int((n.q<0.05).sum())
    # label permutation null on treat+ctrl only
    labs=np.array([1]*len(treat)+[0]*len(ctrl)); allc=list(treat)+list(ctrl)
    rng=np.random.default_rng(0); nulls=[]
    for k in range(20):
        pl=rng.permutation(labs); t2=[c for c,x in zip(allc,pl) if x]; c2=[c for c,x in zip(allc,pl) if not x]
        nulls.append(int((de(L,t2,c2).q<0.05).sum()))
    r['perm_null_DE_mean']=float(np.mean(nulls)); r['perm_null_DE_max']=int(np.max(nulls));
    r['perm_p']=float((1+sum(np.array(nulls)>=n05))/(len(nulls)+1))
    res[name]=r; sig[name]=dd['lfc']
    return dd

# --- GSE158969: BT-474, 10 untreated / 10 Herceptin / 10 biosimilar
x=pd.read_excel(D+'GSE158969_RSEM_expected_counts.xlsx',sheet_name='Table_S1')
C=x.loc[:,['Control '+str(i) for i in range(1,11)]].astype(float); C.index=x['genes']
H=x.loc[:,['Herceptin '+str(i) for i in range(1,11)]].astype(float); H.index=x['genes']
B=x.loc[:,['Biosimilar '+str(i) for i in range(1,11)]].astype(float); B.index=x['genes']
L158=norm_log(pd.concat([C,H,B],axis=1)); L158=L158[~L158.index.duplicated()]
col=list(C.columns); hc=list(H.columns); bc=list(B.columns)
d158=summarize('GSE158969_Herceptin_vs_untreated_BT474',L158,hc,col)
dbio=de(L158,bc,col); dher_bio=de(L158,hc,bc)
res['GSE158969_biosimilar']={'DE_q<0.05_biosim_vs_untreated':int((dbio.q<0.05).sum()),
  'DE_q<0.05_Her_vs_biosim':int((dher_bio.q<0.05).sum()),
  'pearson_lfc_Her_vs_biosim':float(stats.pearsonr(d158.lfc,dbio.lfc).statistic),
  'spearman_lfc_Her_vs_biosim':float(stats.spearmanr(d158.lfc,dbio.lfc).statistic),
  'sign_concordance_top500_Her':float(np.mean(np.sign(d158.lfc.reindex(d158.lfc.abs().nlargest(500).index))==np.sign(dbio.lfc.reindex(d158.lfc.abs().nlargest(500).index))))}
sig['GSE158969_biosimilar']=dbio['lfc']

# --- GSE284388: SKBR3, 8 untreated / 8 Herceptin / 8 biosimilar
y=pd.read_excel(D+'GSE284388_RSEM_expected_counts.xlsx',sheet_name='Sheet1')
sc=[c for c in y.columns if c.startswith('Con')]; sh=[c for c in y.columns if c.startswith('Her')]; sb=[c for c in y.columns if c.startswith('Bios')]
mat=y[sc+sh+sb].astype(float); mat.index=y['SYMBOL'].fillna(y['ENSEMBL'])
mat=mat.groupby(level=0).sum()
L284=norm_log(mat)
d284=summarize('GSE284388_Herceptin_vs_untreated_SKBR3',L284,sh,sc)
db284=de(L284,sb,sc)
res['GSE284388_biosimilar']={'DE_q<0.05_biosim_vs_untreated':int((db284.q<0.05).sum()),
  'pearson_lfc_Her_vs_biosim':float(stats.pearsonr(d284.lfc,db284.lfc).statistic)}
sig['GSE284388_biosimilar']=db284['lfc']

# --- GSE121105: BT474 parental (3), trastuzumab 3d (3), trastuzumab+pertuzumab (3), resistant pools
g=pd.read_csv(D+'GSE121105_geneCount.csv.gz',index_col=0)
g.index=[i.split('|')[0] for i in g.index]; g=g.groupby(level=0).sum()
L121=norm_log(g)
par=[c for c in g.columns if c.startswith('Sample_BT474_')][:3]
t10=[c for c in g.columns if '_10T_' in c][:3]
tp=[c for c in g.columns if '_10T10P_' in c][:3]
d121=summarize('GSE121105_trastuzumab3d_vs_parental_BT474',L121,t10,par)
sig['GSE121105_tras_pert']=de(L121,tp,par)['lfc']

# --- TCGA-derived proliferation signature (genes co-expressed with MKI67 in 1078 breast tumours)
E=pd.read_csv(D+'xena_HiSeqV2.gz',sep='\t',index_col=0)
cl=pd.read_csv(D+'BRCA_clinicalMatrix',sep='\t',index_col=0,low_memory=False)
CN=pd.read_csv(D+'xena_Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes.gz',sep='\t',index_col=0)
samples=sorted(set(E.columns)&set(CN.columns)&set(cl.index))
Es=E[samples].astype(np.float32); mk=Es.loc['MKI67'].values
A=Es.values; Ac=A-A.mean(axis=1,keepdims=True); mc=mk-mk.mean()
r=(Ac@mc)/(np.sqrt((Ac**2).sum(axis=1))*np.sqrt((mc**2).sum()))
rr=pd.Series(r,index=Es.index)
prol=set(rr[rr>=0.6].index)-{'MKI67'}
res['proliferation_signature']={'n_TCGA_tumours':len(samples),'n_genes_r>=0.6_with_MKI67':len(prol),
  'median_r':float(rr.median()),'MKI67_top_corr_genes':rr.nlargest(10).round(3).to_dict()}
for k,v in sig.items():
    s=v.dropna(); p=s.index.isin(prol)
    if p.sum()<20: continue
    u=stats.mannwhitneyu(s[p],s[~p],alternative='less')
    res.setdefault('proliferation_signature_effect',{})[k]={'n_sig_genes':int(p.sum()),
      'median_lfc_proliferation':float(s[p].median()),'median_lfc_background':float(s[~p].median()),
      'delta':float(s[p].median()-s[~p].median()),'p':float(u.pvalue)}

# --- convergence of drug signatures across independent datasets
pairs=[('GSE158969_Herceptin_vs_untreated_BT474','GSE158969_biosimilar'),
       ('GSE158969_Herceptin_vs_untreated_BT474','GSE284388_Herceptin_vs_untreated_SKBR3'),
       ('GSE158969_Herceptin_vs_untreated_BT474','GSE121105_trastuzumab3d_vs_parental_BT474'),
       ('GSE158969_Herceptin_vs_untreated_BT474','GSE121105_tras_pert'),
       ('GSE284388_Herceptin_vs_untreated_SKBR3','GSE121105_trastuzumab3d_vs_parental_BT474'),
       ('GSE284388_Herceptin_vs_untreated_SKBR3','GSE284388_biosimilar')]
res['signature_concordance']={}
for a,b in pairs:
    x1,x2=sig[a].align(sig[b],join='inner'); ok=np.isfinite(x1)&np.isfinite(x2); x1,x2=x1[ok],x2[ok]
    res['signature_concordance'][a+' vs '+b]={'n_genes':int(ok.sum()),'pearson_r':float(stats.pearsonr(x1,x2).statistic),
      'spearman_rho':float(stats.spearmanr(x1,x2).statistic),'p':float(stats.pearsonr(x1,x2).pvalue),
      'sign_concordance_top500':float(np.mean(np.sign(x1.reindex(x1.abs().nlargest(500).index))==np.sign(x2.reindex(x1.abs().nlargest(500).index))))}
json.dump(res,open(OUT+'geo_her2_perturb.json','w'),indent=2,default=float)
for k,v in res.items(): print(k,str(v)[:1200])

import pandas as pd, numpy as np, json
from scipy import stats
D='/app/data/depmap/'
d=pd.read_csv('/app/analysis/depmap_cohort.csv')
E=pd.read_csv(D+'CRISPRGeneEffect.csv')
E=E.set_index('ModelID').astype(np.float32)
genes=np.array(E.columns)
# align
rows=d[d.ModelID.isin(E.index)].copy().set_index('ModelID')
Y=E.loc[rows.index].values
print('gene effect matrix',Y.shape,'models',len(rows))
# helper z-score
def z(x):
 x=np.asarray(x,float); m=np.nanmean(x); s=np.nanstd(x); return (x-m)/s if s>0 else np.zeros_like(x)
rows['ESR1_z']=z(rows.ESR1)
rows['RB1_expr_z']=z(rows.RB1_expr)
rows['RB1_CN_z']=z(rows.RB1_CN)
rows['RB_dam_num']=rows.RB_dam.fillna(False).astype(float)
# functional-loss score: low expression, low CN, damaging mutation (higher = more loss)
rows['RB_loss_score']=z(np.nan_to_num(-rows.RB1_expr_z,nan=0)+np.nan_to_num(-rows.RB1_CN_z,nan=0)+2*np.nan_to_num(rows.RB_dam_num,nan=0))
rows['ESR1_x_RB']=rows.ESR1_z*rows.RB_loss_score
rows['PRMT5_expr_z']=z(rows.PRMT5_expr)
rows['PRMT5_CN_z']=z(rows.PRMT5_CN)
rows['model_efficacy_z']=z(rows.model_efficacy)
rows['qc_auc_z']=z(rows.qc_auc)
# OLS with one common design and all gene outcomes
def fit(subset,covs,key):
 s=rows.loc[subset].copy()
 X=np.column_stack([np.ones(len(s))]+[s[c].values for c in covs])
 yy=Y[np.searchsorted(rows.index,s.index)] if False else E.loc[s.index].values
 ok=np.isfinite(X).all(axis=1)&np.isfinite(s.PRMT5_GE)
 X=X[ok]; yy=yy[ok]; s=s[ok]
 XtX_inv=np.linalg.pinv(X.T@X)
 B=XtX_inv@X.T@yy
 resid=yy-X@B
 dof=len(s)-X.shape[1]
 s2=(resid**2).sum(axis=0)/dof
 se=np.sqrt(np.outer(np.diag(XtX_inv),s2))
 T=B/se
 out={'n':len(s),'covs':covs}
 for i,c in enumerate(['intercept']+covs):
  out[c]={'beta_prmt5':float(B[i,list(genes).index('PRMT5 (10419)')]),'t_prmt5':float(T[i,list(genes).index('PRMT5 (10419)')]),'p_prmt5':float(2*stats.t.sf(abs(T[i,list(genes).index('PRMT5 (10419)')]),dof)),'rank_more_negative':int((T[i]<T[i,list(genes).index('PRMT5 (10419)')]).sum()+1),'ngenes':len(genes)}
 # BH FDR from two-sided t p-values for each coefficient of interest
 for c in covs:
  i=covs.index(c)+1
  p=2*stats.t.sf(abs(T[i]),dof); p=np.sort(p); q=p*len(p)/(np.arange(len(p))+1); q=np.minimum.accumulate(q[::-1])[::-1]
  out[c]['q_prmt5']=float(np.interp(out[c]['p_prmt5']*0+stats.t.sf(abs(out[c]['t_prmt5']),dof)*2,p,np.clip(q,0,1)))
 # control-gene calibration
 p_genes=set(pd.read_csv(D+'AchillesCommonEssentialControls.csv').Gene)
 n_genes=set(pd.read_csv(D+'AchillesNonessentialControls.csv').Gene)
 for lab,gs in [('common_essential',p_genes),('nonessential',n_genes)]:
  idx=[list(genes).index(x) for x in gs if x in genes]
  out.setdefault('controls',{})[lab]={c:{'mean_t':float(np.nanmean(T[covs.index(c)+1,idx])),'sd_t':float(np.nanstd(T[covs.index(c)+1,idx]))} for c in covs}
 print(key,'n',len(s))
 for c in covs: print(' ',c,out[c]['beta_prmt5'],out[c]['t_prmt5'],'p',out[c]['p_prmt5'],'rank',out[c]['rank_more_negative'],'/',len(genes))
 return out,s,X,yy,T,dof
# Breast-only interaction
covs=['ESR1_z','RB_loss_score','ESR1_x_RB','PRMT5_expr_z','PRMT5_CN_z','model_efficacy_z','qc_auc_z']
breast=rows[rows.breast_cancer & rows.PRMT5_expr.notna() & rows.RB1_expr.notna() & rows.model_efficacy.notna() & rows.qc_auc.notna()].index
r_breast,sb,Xb,Yb,Tb,dofb=fit(breast,covs,'BREAST')
# Pan-cancer interaction with lineage fixed effects
lineages=rows.OncotreeLineage.fillna('NA')
for lin in lineages.value_counts().head(20).index[1:]:
 rows['lin_'+lin]=(lineages==lin).astype(float)
lincovs=['lin_'+x for x in lineages.value_counts().head(20).index[1:]]
pan_covs=['ESR1_z','RB_loss_score','ESR1_x_RB','PRMT5_expr_z','PRMT5_CN_z','model_efficacy_z','qc_auc_z']+lincovs
pan=rows[rows.PRMT5_expr.notna() & rows.RB1_expr.notna() & rows.model_efficacy.notna() & rows.qc_auc.notna()].index
r_pan,sp,Xp,Yp,Tp,dofp=fit(pan,pan_covs,'PANCANCER')
# Simple group contrasts on PRMT5
def contrast(a,b,label):
 x=rows.loc[a,'PRMT5_GE'].dropna(); y=rows.loc[b,'PRMT5_GE'].dropna()
 tt=stats.ttest_ind(x,y,equal_var=False); u=stats.mannwhitneyu(x,y)
 sd=np.sqrt((x.var(ddof=1)*(len(x)-1)+y.var(ddof=1)*(len(y)-1))/(len(x)+len(y)-2))
 cohen=(x.mean()-y.mean())/sd
 print(label,'n',len(x),len(y),'means',x.mean(),y.mean(),'diff',x.mean()-y.mean(),'cohen_d',cohen,'welch_p',tt.pvalue,'MWU_p',u.pvalue)
 return dict(n=[len(x),len(y)],means=[float(x.mean()),float(y.mean())],diff=float(x.mean()-y.mean()),cohen_d=float(cohen),welch_p=float(tt.pvalue),mwu_p=float(u.pvalue))
group={}
group['ERpos_vs_ERneg_breast']=contrast(rows[rows.breast_cancer&rows.ER_meta.eq('ER+')].index,rows[rows.breast_cancer&rows.ER_meta.eq('ER-')].index,'ER+ vs ER- breast')
group['RB_def_vs_other_breast']=contrast(rows[rows.breast_cancer&rows.RB_def.eq(True)].index,rows[rows.breast_cancer&rows.RB_def.eq(False)].index,'RB_def vs other breast')
group['RB_loss_topquartile_vs_bottom_breast']=contrast(rows[rows.breast_cancer&(rows.RB_loss_score>=rows.loc[rows.breast_cancer,'RB_loss_score'].quantile(.75))].index,rows[rows.breast_cancer&(rows.RB_loss_score<=rows.loc[rows.breast_cancer,'RB_loss_score'].quantile(.25))].index,'RB_loss high vs low quartile breast')
group['ERpos_vs_all_other']=contrast(rows[rows.breast_cancer&rows.ER_meta.eq('ER+')].index,rows[~(rows.breast_cancer&rows.ER_meta.eq('ER+'))].index,'ER+ breast vs all other lines')
# genome-wide ER+ vs ER- breast t-stat rank
idx1=rows[rows.breast_cancer&rows.ER_meta.eq('ER+')].index; idx2=rows[rows.breast_cancer&rows.ER_meta.eq('ER-')].index
A=E.loc[idx1].values; B=E.loc[idx2].values
ma=np.nanmean(A,axis=0); mb=np.nanmean(B,axis=0); va=np.nanvar(A,axis=0,ddof=1); vb=np.nanvar(B,axis=0,ddof=1)
tt=(ma-mb)/np.sqrt(va/len(idx1)+vb/len(idx2)); df=(va/len(idx1)+vb/len(idx2))**2/((va/len(idx1))**2/(len(idx1)-1)+(vb/len(idx2))**2/(len(idx2)-1))
p=2*stats.t.sf(abs(tt),df)
j=list(genes).index('PRMT5 (10419)')
print('\nERpos-vs-ERneg genomewide PRMT5 t',tt[j],'p',p[j],'negative rank',int((tt<tt[j]).sum()+1),'BHq',float(np.clip(np.sort(p)*len(p)/(np.arange(len(p))+1),0,1)[np.searchsorted(np.sort(p),p[j])]))
json.dump({'breast_model':r_breast,'pan_model':r_pan,'group_contrasts':group,'ER_contrast_genomewide':{'t':float(tt[j]),'p':float(p[j]),'rank_more_negative':int((tt<tt[j]).sum()+1),'ngenes':len(genes)}},open('/app/analysis/depmap_stats.json','w'),indent=2)

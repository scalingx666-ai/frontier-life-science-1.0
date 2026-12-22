"""Prediction check: can ERBB2 amplification/expression predict ERBB2 knockout dependency?
DepMap 24Q2, all lineages; 5-fold cross-validated logistic regression + permutation null.
"""
import json, numpy as np, pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
D='/app/data/'; OUT='/app/analysis/outputs/'
def col(f,gene='ERBB2'):
    h=pd.read_csv(f,nrows=0); c=[x for x in h.columns if x.startswith(gene+' (')][0]
    return pd.read_csv(f,usecols=[h.columns[0],c],index_col=0)[c]
cn=col(D+'OmicsAbsoluteCNGene.csv'); ex=col(D+'OmicsExpressionProteinCodingGenesTPMLogp1.csv'); ge=col(D+'CRISPRGeneEffect.csv')
idx=sorted(set(cn.index)&set(ex.index)&set(ge.index))
df=pd.DataFrame({'CN':cn.loc[idx],'EX':ex.loc[idx],'GE':ge.loc[idx]})
df['log2CN']=np.log2(df.CN/2)
model=pd.read_csv(D+'Model.csv',index_col=0)
df['breast']=(model.OncotreeLineage.reindex(idx)=='Breast').astype(float)
res={'n_lines':len(df)}
for thr in [-0.5,-1.0]:
    y=(df.GE<thr).astype(int); r={'n_dependent':int(y.sum()),'prevalence':float(y.mean())}
    for f in ['CN','log2CN','EX']:
        r['auc_'+f]=float(roc_auc_score(y,df[f]))
    pipe=make_pipeline(StandardScaler(),LogisticRegression(max_iter=2000,class_weight='balanced'))
    cv=StratifiedKFold(5,shuffle=True,random_state=0)
    pr=cross_val_predict(pipe,df[['log2CN','EX']].values,y,cv=cv,method='predict_proba')[:,1]
    r['cv_auc_log2CN+EX']=float(roc_auc_score(y,pr))
    pr2=cross_val_predict(pipe,df[['log2CN','EX','breast']].values,y,cv=cv,method='predict_proba')[:,1]
    r['cv_auc_plus_breast']=float(roc_auc_score(y,pr2))
    rng=np.random.default_rng(0); nulls=[]
    for k in range(20):
        ys=rng.permutation(y.values)
        p=cross_val_predict(pipe,df[['log2CN','EX']].values,ys,cv=cv,method='predict_proba')[:,1]
        nulls.append(roc_auc_score(ys,p))
    r['permuted_label_cv_auc_mean']=float(np.mean(nulls)); r['permuted_label_cv_auc_max']=float(np.max(nulls))
    fitted=make_pipeline(StandardScaler(),LogisticRegression(max_iter=2000,class_weight='balanced')).fit(df[['log2CN','EX']].values,y)
    r['coefficients_standardized']={'log2CN':float(fitted[-1].coef_[0][0]),'EX':float(fitted[-1].coef_[0][1])}
    r['spearman_CN_GE']=float(stats.spearmanr(df.log2CN,df.GE).statistic)
    res[f'dependency_GE<{thr}']=r
json.dump(res,open(OUT+'depmap_predict.json','w'),indent=2)
print(json.dumps(res,indent=2))

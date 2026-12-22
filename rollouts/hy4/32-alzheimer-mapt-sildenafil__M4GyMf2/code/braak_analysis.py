import pandas as pd, numpy as np, pickle, statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score
E=pd.read_pickle('/app/data/GSE131617_genelevel.pkl'); E=E[E.ID_REF.astype(str).str.match(r'^\d+$')].copy(); E['ID_REF']=E.ID_REF.astype(int)
E=E.set_index('ID_REF')
map_=pickle.load(open('/app/data/GPL5175_map.pkl','rb'))
S=pd.read_csv('/app/analysis/tables/GSE131617_samples.csv'); C=pd.read_csv('/app/analysis/tables/GSE131617_subjects.csv')
C['stage']=C.braak_nft.map({'0':0,'I-II':1,'III-IV':2,'V-VI':3})
C['apoe4']=C.apoe.astype(str).str.contains('4').astype(int)
C['sexM']=(C.sex=='M').astype(int)
C['ad_dx']=C.diagnosis.str.contains('AD|EAD|NFTD',case=False,regex=True).astype(int)
print('subjects',C.shape,'stage',C.stage.value_counts().to_dict())
X=E[S.gsm.tolist()]
# subject-level average over 3 regions
subj=S.groupby('subject').gsm.apply(list)
A=pd.DataFrame({s:X[g].mean(axis=1) for s,g in subj.items()})
C=C.set_index('subject').loc[A.columns]
# gene map for major symbol (first)
sym={k:(v[0] if v else '') for k,v in map_.items()}
# neuronal injury composite from marker genes
markers=['SYT1','MAP2','NEFL','SYP','SNAP25','RBFOX3','TUBB3','DCX','STMN2','NEFM','GAP43','CALB1']
mk=[k for k,v in sym.items() if v in markers and k in A.index]
print('neuronal markers used',[(sym[k],k) for k in mk])
Z=(A.loc[mk]-A.loc[mk].mean(axis=1).values.reshape(-1,1)).div(A.loc[mk].std(axis=1).values.reshape(-1,1))
C['neuronal_z']=Z.mean(axis=0).values
cols=['stage','age','pmi','brain_weight','sexM','apoe4']
base=sm.add_constant(C[cols].astype(float))
def trend(Y,Xd):
    Yc=Y.values-Y.values.mean(axis=1,keepdims=True)
    B=np.linalg.lstsq(Xd.values,Yc.T,rcond=None)[0]
    pred=Xd.values@B
    sse=((Yc.T-pred)**2).sum(axis=0); df=len(Xd)-Xd.shape[1]
    se=np.sqrt(sse/df*np.linalg.inv(Xd.values.T@Xd.values)[1,1])
    t=B[1]/se; p=2*stats.t.sf(abs(t),df)
    return B[1],t,p,multipletests(p,method='fdr_bh')[1]
slope,t,p,q=trend(A,base)
res=pd.DataFrame({'probe':A.index,'symbol':[sym.get(k,'') for k in A.index],'slope':slope,'t':t,'p':p,'q':q})
res.to_csv('/app/analysis/tables/GSE131617_braak_trend.csv',index=False)
print('FDR<0.05 genes',(res.q<0.05).sum(),'FDR<0.1',(res.q<0.1).sum())
print('top up',res[res.slope>0].nsmallest(12,'p')[['probe','symbol','slope','p','q']].to_string(index=False))
print('top down',res[res.slope<0].nsmallest(12,'p')[['probe','symbol','slope','p','q']].to_string(index=False))
for g in ['MAPT','SYT1','MAP2','NEFL','GFAP','AQP4','GSK3B','PDE5A']:
    z=res[res.symbol==g]
    print('GENE',g,z[['probe','slope','p','q']].to_dict('records'))
# sensitivity: add neuronal composite and AD diagnosis
for extra in [['neuronal_z'],['neuronal_z','ad_dx'],['ad_dx']]:
    Xd=sm.add_constant(C[cols+extra].astype(float))
    s,_,pp,qq=trend(A,Xd); r=pd.DataFrame({'probe':A.index,'q':qq,'p':pp})
    print('SENS',extra,'FDR<0.05',(qq<0.05).sum(),'MAPT',r[r.probe==3723687][['p','q']].values.tolist(),'corr slope with base',np.corrcoef(s,slope)[0,1])
# MAPT subject-level stats
mapt=A.loc[3723687]
print('MAPT mean by stage',C.assign(mapt=mapt.values).groupby('stage').mapt.agg(['mean','std','count']).to_dict('index'))
print('MAPT spearman stage',stats.spearmanr(C.stage,mapt))
print('neuronal_z spearman stage',stats.spearmanr(C.stage,C.neuronal_z))
print('MAPT spearman neuronal_z',stats.spearmanr(mapt,C.neuronal_z))
# nested CV prediction high (III-IV,V-VI) vs low (0,I-II) Braak from expression
y=(C.stage>=2).astype(int).values
gset=A.index[(A.notna().all(axis=1))]
F=A.loc[gset].T.values; F=(F-F.mean(0))/ (F.std(0)+1e-9)
genes=np.array(gset)
def cv_auc(Feat,y,seed=0,perm=False):
    yy=y.copy()
    if perm: yy=np.random.default_rng(seed).permutation(yy)
    aucs=[]; skf=StratifiedKFold(5,shuffle=True,random_state=seed)
    for tr,te in skf.split(Feat,yy):
        # inner feature selection by correlation with y in training only
        if Feat.shape[1]>20:
            c=np.array([np.corrcoef(Feat[tr,j],yy[tr])[0,1] for j in range(Feat.shape[1])])
            sel=np.argsort(np.abs(c))[-100:]
        else: sel=np.arange(Feat.shape[1])
        m=LogisticRegression(C=0.1,max_iter=2000).fit(Feat[tr][:,sel],yy[tr])
        aucs.append(roc_auc_score(yy[te],m.predict_proba(Feat[te][:,sel])[:,1]))
    return np.mean(aucs)
print('CV AUC expression signature',cv_auc(F,y))
cov=C[['age','pmi','brain_weight','sexM','apoe4']].values.astype(float); cov=(cov-cov.mean(0))/(cov.std(0)+1e-9)
print('CV AUC covariates (no stage)',cv_auc(cov,y))
print('CV AUC covariates+neuronal',cv_auc(np.column_stack([cov,C[['neuronal_z']].values]),y))
print('CV AUC neuronal composite',cv_auc(C[['neuronal_z']].values,y))
perms=[cv_auc(F,y,seed=i,perm=True) for i in range(10)]
print('CV AUC permuted labels mean',np.mean(perms),'range',min(perms),max(perms))
# region-specific early/late contrasts (BH within each contrast)
Sc=S.drop(columns=['stage']).merge(C.rename_axis('subject').reset_index()[['subject','stage','age','pmi','brain_weight','sexM','apoe4','neuronal_z','ad_dx']],on='subject')
def contrast(reg,lo,hi):
    g=Sc[(Sc.region==reg)&Sc.stage.isin([lo,hi])]
    g1=g[g.stage==lo].gsm.tolist(); g2=g[g.stage==hi].gsm.tolist()
    a=X[g1].mean(axis=1); b=X[g2].mean(axis=1)
    v1=X[g1].var(axis=1); v2=X[g2].var(axis=1)
    se=np.sqrt(v1/len(g1)+v2/len(g2)); tt=(b-a)/se
    pp=2*stats.t.sf(abs(tt),len(g1)+len(g2)-2)
    qq=multipletests(np.nan_to_num(pp,nan=1),method='fdr_bh')[1]
    return (qq<0.05).sum(),(qq<0.1).sum(),np.nanmean(b-a),qq
for reg in ['EC','TC','FC']:
    for lo,hi,name in [(0,1,'early 0->I-II'),(2,3,'late III-IV->V-VI')]:
        n1,n2,mean_diff,qq=contrast(reg,lo,hi)
        print('CONTRAST',reg,name,'n_FDR05',n1,'n_FDR10',n2,'mean_diff',round(mean_diff,4),'MAPT q',round(qq[A.index.get_loc(3723687)],4))

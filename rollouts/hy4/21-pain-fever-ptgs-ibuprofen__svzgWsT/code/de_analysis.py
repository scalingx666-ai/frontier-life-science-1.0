import json,pandas as pd,numpy as np,csv
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
ANN=json.load(open('tables/probe2symbol.json'))
S='/app/data/raw/biostudies/files/'
def groups(acc):
    rows=list(csv.reader(open(S+acc+'.sdrf.txt'),delimiter='\t'))
    h=rows[0]; return h,rows[1:]
def sym_of(idx):
    return {str(int(float(i))) if not isinstance(i,str) else i.split('.')[0]:ANN.get(str(int(float(i))) if not isinstance(i,str) else i.split('.')[0]) for i in idx}
def fdr(p): return multipletests(p,method='fdr_bh')[1]
def welch(M,a,b):
    x=M[a].values;y=M[b].values
    lfc=x.mean(1)-y.mean(1)
    t,p=stats.ttest_ind(x,y,axis=1,equal_var=False)
    return lfc,p,fdr(np.nan_to_num(p,nan=1))
GENES=['Ptgs1','Ptgs2','Ptges','Ptges2','Ptges3','Ptger1','Ptger2','Ptger3','Ptger4','Ptgfr','Ptgdr','Ptgdr2','Ptgds','Hpgds','Tbxas1','Akr1b3','Il6','Il1b','Tnf','Nfkbia','Socs3','Ccl2','Actb','Gapdh','Rpl13a','Trpv1','Scn10a','Scn9a','Calca','Nppb']
# ===== E-GEOD-34673: hypothalamus LPS x IL6 genotype =====
acc='E-GEOD-34673'; M=pd.read_csv(f'tables/expr_{acc}.csv.gz',index_col=0)
M.index=[str(int(float(i))) for i in M.index]; syms=sym_of(M.index)
h,rows=groups(acc)
design={r[0].split()[0]:{'title':r[3],'var':r[45],'treat':'LPS' if 'lipopolysaccharide' in r[42].lower() else 'saline'} for r in rows}
M=M[[c for c in M.columns if c in design]]
grp=pd.DataFrame(design)[M.columns].T
wtL=[c for c in M.columns if grp.loc[c,'var']=='WT' and grp.loc[c,'treat']=='LPS']; wtS=[c for c in M.columns if grp.loc[c,'var']=='WT' and grp.loc[c,'treat']=='saline']
koL=[c for c in M.columns if grp.loc[c,'var']=='IL-6 KO' and grp.loc[c,'treat']=='LPS']; koS=[c for c in M.columns if grp.loc[c,'var']=='IL-6 KO' and grp.loc[c,'treat']=='saline']
print(f'=== {acc} groups: WT LPS={len(wtL)} WT saline={len(wtS)} KO LPS={len(koL)} KO saline={len(koS)}; probes={len(M)}')
lfc,p,q=welch(M,wtL,wtS); lfcK,pK,qK=welch(M,koL,koS); lfcAll,pAll,qAll=welch(M,wtL+koL,wtS+koS)
res=pd.DataFrame({'sym':[syms[i] for i in M.index],'lfc_WT':lfc,'p_WT':p,'q_WT':q,'lfc_KO':lfcK,'q_KO':qK,'lfc_all':lfcAll,'q_all':qAll},index=M.index)
res.to_csv(f'tables/de_{acc}.csv')
print('global: WT LPS/saline probes q<0.05:',(q<0.05).sum(),'|lfc|>1 & q<0.05:',((q<0.05)&(abs(lfc)>1)).sum())
for g in GENES:
    rr=res[res.sym==g]
    if len(rr):
        for i,r in rr.iterrows(): print(f'  {g:9s} probe {i}: WT lfc={r.lfc_WT:+.3f} q={r.q_WT:.3g} | KO lfc={r.lfc_KO:+.3f} q={r.q_KO:.3g} | all lfc={r.lfc_all:+.3f} q={r.q_all:.3g}')
r=res[res.sym=='Ptgs2'].iloc[0]; print('Ptgs2 rank by |lfc| among all probes (WT):',int((abs(lfc)>abs(r.lfc_WT)).sum()+1),'of',len(lfc),'; rank by p:',int((p<r.p_WT).sum()+1))
# interaction OLS
Y=M.values; T=np.array([1 if design[c]['treat']=='LPS' else 0 for c in M.columns]); K=np.array([1 if design[c]['var']=='IL-6 KO' else 0 for c in M.columns])
X=np.column_stack([np.ones(len(T)),T,K,T*K])
beta=np.linalg.lstsq(X,Y.T,rcond=None)[0]
resid=Y.T-X@beta; dof=len(T)-4; s2=(resid**2).sum(0)/dof
se=np.sqrt(s2*np.linalg.inv(X.T@X)[2,2]); tv=beta[2]/se; pv=2*stats.t.sf(abs(tv),dof)
print('Ptgs2 interaction (LPS x genotype) beta=',round(beta[2][list(M.index).index(res[res.sym=="Ptgs2"].index[0])],3),'p=',round(pv[list(M.index).index(res[res.sym=="Ptgs2"].index[0])],4))
# ===== E-GEOD-67306: ibuprofen =====
acc2='E-GEOD-67306'; M2=pd.read_csv(f'tables/expr_{acc2}.csv.gz',index_col=0); M2.index=[str(int(float(i))) for i in M2.index]; s2m=sym_of(M2.index)
h2,r2=groups(acc2)
d2={}
for r in r2:
    g=r[0].split()[0]
    d2[g]={'compound':r[38].strip(),'genotype':r[37],'title':r[9]}
M2=M2[[c for c in M2.columns if c in d2]]
Ibu=[c for c in M2.columns if d2[c]['compound']=='ibuprofen']; Con=[c for c in M2.columns if d2[c]['compound']=='none']
lfc2,p2,q2=welch(M2,Ibu,Con)
res2=pd.DataFrame({'sym':[s2m[i] for i in M2.index],'lfc':lfc2,'p':p2,'q':q2},index=M2.index); res2.to_csv(f'tables/de_{acc2}.csv')
print(f'=== {acc2}: ibuprofen={len(Ibu)} control={len(Con)}, probes={len(M2)}, q<0.05: {(q2<0.05).sum()}')
for g in GENES:
    rr=res2[res2.sym==g]
    for i,r in rr.iterrows(): print(f'  {g:9s} probe {i}: lfc={r.lfc:+.3f} p={r.p:.3g} q={r.q:.3g}')
# ===== E-GEOD-46546: nociceptor baseline =====
acc3='E-GEOD-46546'; M3=pd.read_csv(f'tables/expr_{acc3}.csv.gz',index_col=0); M3.index=[str(int(float(i))) for i in M3.index]; s3=sym_of(M3.index)
h3,r3=groups(acc3); d3={r[0].split()[0]:r[35] for r in r3}
M3=M3[[c for c in M3.columns if c in d3]]
logM=np.log2(M3+1)
med=logM.median(1)
print(f'=== {acc3}: {len(M3.columns)} FACS-purified nociceptor samples, {len(M3)} probes; linear intensity median={np.median(M3.values):.1f}')
for g in GENES:
    for i in logM.index[s3 and [s3.get(k)==g for k in logM.index]] if False else []:
        pass
    idx=[i for i in logM.index if s3.get(i)==g]
    for i in idx:
        v=logM.loc[i]; pct=(med<v.mean()).mean()*100
        print(f'  {g:9s} probe {i}: mean log2(int+1)={v.mean():.2f} (linear {2**v.mean()-1:.0f}), percentile of probe median={pct:.1f}, DRG={v[[c for c in v.index if "DRG" in d3[c] and False]].mean() if False else ""}')
json.dump({'34673':{'nWT_L':len(wtL),'nWT_S':len(wtS),'nKO_L':len(koL),'nKO_S':len(koS)},'67306':{'nIbu':len(Ibu),'nCon':len(Con)}},open('tables/design_counts.json','w'),indent=1)

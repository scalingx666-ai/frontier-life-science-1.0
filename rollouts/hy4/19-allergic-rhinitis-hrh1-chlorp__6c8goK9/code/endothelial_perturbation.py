import pandas as pd,numpy as np
from scipy import stats
from scipy.special import comb
# GSE211726: shNT vs shHRH1, all histamine-treated (10 uM, 1h), normalized counts and deposited DE stats
D=pd.read_csv('data/GSE211726_DEG_NT_vs_KD.txt.gz',sep='\t')
D['symbol']=D.symbol.astype(str)
print('GSE211726 rows',D.shape,'columns',D.columns.tolist())
print('HRH1 row\n',D[D.symbol=='HRH1'].to_string(index=False))
print('deposited padj<.05',int((D.padj_NT_treat_vs_KD<.05).sum()),'positive log2FC>1 & padj<.05',int(((D.log2FC_NT_treat_vs_KD>1)&(D.padj_NT_treat_vs_KD<.05)).sum()),'negative log2FC<-1 & padj<.05',int(((D.log2FC_NT_treat_vs_KD<-1)&(D.padj_NT_treat_vs_KD<.05)).sum()))
nt=D[['NT1','NT2','NT3']].to_numpy(); kd=D[['KD1','KD2','KD3']].to_numpy(); L=np.log2(np.c_[nt,kd]+1)
t,p=stats.ttest_ind(L[:,:3],L[:,3:],axis=1,equal_var=False)
q=np.ones(len(p)); ok=np.isfinite(p); q[ok]=stats.false_discovery_control(p[ok],method='bh')
D['own_log2FC_NT_minus_KD']=L[:,:3].mean(1)-L[:,3:].mean(1); D['own_p']=p; D['own_q']=q
print('own Welch t HRH1 t,p,q',D.loc[D.symbol=='HRH1',['own_log2FC_NT_minus_KD','own_p','own_q']].to_string(index=False))
print('own q<.05',int((q<.05).sum()),'corr own vs deposited log2FC',round(stats.spearmanr(D.own_log2FC_NT_minus_KD,D.log2FC_NT_treat_vs_KD).statistic,3))
# GSE58663: independent histamine/VEGFA/untreated HUVEC RNA-seq RPKM
R=pd.read_csv('data/GSE58663_Gene_Expression_RPKM.txt.gz',sep='\t',low_memory=False)
cols=[c for c in R.columns if c.endswith('_RPKM')]
print('\nGSE58663 rows',R.shape,'RPKM columns',cols)
G=R.groupby('Symbol',as_index=False)[cols].sum()
notx=G[[c for c in cols if 'notx' in c]].to_numpy(); veg=G[[c for c in cols if 'VEGFA' in c]].to_numpy(); his=G[[c for c in cols if 'Histamine' in c]].to_numpy()
G['notx_mean']=notx.mean(1); G['his_mean']=his.mean(1); G['veg_mean']=veg.mean(1)
G['his_log2FC']=np.log2((G.his_mean+0.1)/(G.notx_mean+0.1)); G['veg_log2FC']=np.log2((G.veg_mean+0.1)/(G.notx_mean+0.1))
G['his_consistent']=(his>notx).all(1); G['veg_consistent']=(veg>notx).all(1)
expr=(G.his_mean>1)|(G.notx_mean>1)
hist_up=set(G.Symbol[(G.his_log2FC>1)&(G.his_consistent)&(G.his_mean>1)])
vegf_up=set(G.Symbol[(G.veg_log2FC>1)&(G.veg_consistent)&(G.veg_mean>1)])
print('genes expressed',int(expr.sum()),'histamine-up consistent',len(hist_up),'VEGFA-up consistent',len(vegf_up),'overlap',len(hist_up&vegf_up))
print('HRH1 RPKM\n',G[G.Symbol=='HRH1'][['Symbol',*cols,'his_log2FC']].to_string(index=False))
# GSE147333: independent shNT (ctrl) vs shH1R (HA), all histamine-treated, FPKM
X=pd.read_excel('data/GSE147333_DEG_HA_vs_Ctrl.xlsx')
X['Name']=X['Name '].astype(str).str.strip()
C=X[['ctrl_1','ctrl_2']].to_numpy(); H=X[['HA_1','HA_2']].to_numpy()
X['log2FC_shNT_minus_shH1R']=np.log2((C+1).mean(1)/(H+1).mean(1))
print('\nGSE147333 rows',X.shape,'HRH1 row\n',X[X.Name=='HRH1'][['Name','ctrl_1','ctrl_2','HA_1','HA_2','log2FC_shNT_minus_shH1R']].to_string(index=False))
# independent knockdown-series convergence
A=D[['symbol','own_log2FC_NT_minus_KD','NT1']].rename(columns={'symbol':'Name'}).groupby('Name',as_index=False).agg({'own_log2FC_NT_minus_KD':'mean','NT1':'max'})
B=X[['Name','log2FC_shNT_minus_shH1R','ctrl_1']].groupby('Name',as_index=False).agg({'log2FC_shNT_minus_shH1R':'mean','ctrl_1':'max'})
J=A.merge(B,on='Name')
mask=(J.NT1.to_numpy()>1)&(J.ctrl_1.to_numpy()>1)
print('knockdown series shared genes',len(J),'expressed',int(mask.sum()))
print('Spearman of shNT-vs-shHRH1 log2FC between two independent series',round(stats.spearmanr(J.loc[mask,'own_log2FC_NT_minus_KD'],J.loc[mask,'log2FC_shNT_minus_shH1R']).statistic,3),'p',stats.spearmanr(J.loc[mask,'own_log2FC_NT_minus_KD'],J.loc[mask,'log2FC_shNT_minus_shH1R']).pvalue)
# Histamine response vs HRH1 dependency (GSE211726)
Dg=D.groupby('symbol',as_index=False).agg({'own_log2FC_NT_minus_KD':'mean','own_q':'min','NT1':'max'})
K=G[['Symbol','his_log2FC','veg_log2FC','his_mean']].merge(Dg,left_on='Symbol',right_on='symbol')
K=K[(K.NT1>1)&((K.his_mean>1)|(K.notx_mean if 'notx_mean' in K else K.his_mean)>0)]
print('\nshared expressed genes for histamine-vs-knockdown',len(K))
for name,sig in [('histamine-up',K.Symbol.isin(hist_up)),('VEGFA-up',K.Symbol.isin(vegf_up))]:
 vals=K.loc[sig,'own_log2FC_NT_minus_KD']; rest=K.loc[~sig,'own_log2FC_NT_minus_KD']
 u=stats.mannwhitneyu(vals,rest,alternative='greater')
 frac=(vals>1).mean(); bg=(rest>1).mean()
 print(name,'n',len(vals),'median shNT-vs-KD log2FC',round(vals.median(),3),'background',round(rest.median(),3),'MannWhitney p',u.pvalue,'fraction >1',round(frac,3),'bg',round(bg,3),'OR',round((frac/(1-frac))/(bg/(1-bg)),2))
print('Spearman histamine log2FC vs HRH1-dependency log2FC',round(stats.spearmanr(K.his_log2FC,K.own_log2FC_NT_minus_KD).statistic,3),'p',stats.spearmanr(K.his_log2FC,K.own_log2FC_NT_minus_KD).pvalue)
print('Spearman VEGFA log2FC vs HRH1-dependency log2FC',round(stats.spearmanr(K.veg_log2FC,K.own_log2FC_NT_minus_KD).statistic,3),'p',stats.spearmanr(K.veg_log2FC,K.own_log2FC_NT_minus_KD).pvalue)
# hypergeometric exact test for histamine-up overlap with H1-dependent (padj<.05, log2FC>1)
h1d=set(D.symbol[(D.padj_NT_treat_vs_KD<.05)&(D.log2FC_NT_treat_vs_KD>1)])
bg=set(K.Symbol); A_=len(hist_up&bg); B_=len(h1d&bg); n=len(bg); k=len(hist_up&h1d&bg)
print('H1-dependent set',B_,'hist-up',A_,'overlap',k,'background',n,'hypergeom p',stats.hypergeom.sf(k-1,n,A_,B_),'expected',A_*B_/n)

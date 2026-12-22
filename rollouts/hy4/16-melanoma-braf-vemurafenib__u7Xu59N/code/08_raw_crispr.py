"""Own reconstruction of BRAF knockout depletion from DepMap Avana raw guide read counts."""
import csv, json, time
import numpy as np, pandas as pd
from scipy import stats
D='/app/data/'
t0=time.time()
G=pd.read_csv(D+'AvanaGuideMap.csv')
ce=set(pd.read_csv(D+'AchillesCommonEssentialControls.csv').Gene)
ne=set(pd.read_csv(D+'AchillesNonessentialControls.csv').Gene)
sel=G[(G.Gene=='BRAF (673)')|(G.Gene.isin(ce))|(G.Gene.isin(ne))]
keep=set(sel.sgRNA)
selgene=dict(zip(sel.sgRNA,sel.Gene))
print('guides total',len(G),'selected',len(keep),'BRAF',int((G.Gene=='BRAF (673)').sum()),flush=True)
f=open(D+'AvanaRawReadcounts.csv');r=csv.reader(f);cols=next(r)[1:]
n=len(cols);tot=np.zeros(n);store={};sg=[]
for i,row in enumerate(r):
    v=np.fromstring(','.join(x if x else 'nan' for x in row[1:]),sep=',')
    tot+=np.where(np.isfinite(v),v,0)
    if row[0] in keep:
        store[row[0]]=v.astype(np.float32);sg.append(row[0])
    if i and i%20000==0: print('rows',i,'t',round(time.time()-t0,1),flush=True)
f.close()
print('parsed',i+1,'rows in',round(time.time()-t0,1),'s; stored guides',len(sg),flush=True)
C=pd.DataFrame(np.array([store[s] for s in sg]),index=sg,columns=cols)
C.to_pickle('/app/data/raw_selected_counts.pkl')
np.save('/app/data/raw_column_totals.npy',tot)
# per-million normalization and pDNA-relative LFC
cpm=C/tot[np.newaxis,:]*1e6
pdna={'Avana-4':'pDNA_batch_Avana-4','Avana-3':'pDNA_batch_Avana-3','Avana-2':'pDNA_batch_Avana-2'}
lfc=pd.DataFrame(np.nan,index=C.index,columns=C.columns)
for lib,pcol in pdna.items():
    j=[k for k,c in enumerate(cols) if c.endswith(lib) and c!=pcol]
    lfc.iloc[:,j]=np.log2((cpm.iloc[:,j].values+1)/(cpm[pcol].values[:,None]+1))
genes=pd.Series({s:selgene[s] for s in C.index})
braf_guides=genes[genes=='BRAF (673)'].index
ceg=genes[genes.isin(ce)].index;neg=genes[genes.isin(ne)].index
braf=lfc.loc[braf_guides].median(axis=0)
cess=lfc.loc[ceg].median(axis=0)
ness=lfc.loc[neg].median(axis=0)
# map screens to models
sq=pd.read_csv(D+'AchillesSequenceQCReport.csv')
sc=pd.read_csv(D+'AchillesScreenQCReport.csv')
mp=dict(zip(sc.ScreenID,sc.ModelID))
sq['ModelID']=sq.ScreenID.map(mp)
model=dict(zip(sq.SequenceID,sq.ModelID))
qc=dict(zip(sq.SequenceID,sq.PassesQC))
df=pd.DataFrame({'braf':braf,'common_essential':cess,'nonessential':ness,'model':[model.get(c) for c in cols],
                 'qc':[qc.get(c,False) for c in cols]},index=cols)
df=df[~df.index.str.startswith('pDNA')&df.model.notna()&(df.qc==True)]
g=df.groupby('model')[['braf','common_essential','nonessential']].mean()
print('screens passing QC with model mapping',len(df),'models',len(g),flush=True)
print('median LFC across models: BRAF',round(g.braf.median(),3),'common essential',round(g.common_essential.median(),3),
      'nonessential',round(g.nonessential.median(),3))
# genotype classification and comparison
v600e,braf_other=set(),set()
with open(D+'OmicsSomaticMutations.csv') as f:
    rr=csv.reader(f);hd=next(rr);ix={k:hd.index(k) for k in ['HugoSymbol','ProteinChange','ModelID']}
    for row in rr:
        if row[ix['HugoSymbol']]=='BRAF':(v600e if row[ix['ProteinChange']]=='p.V600E' else braf_other).add(row[ix['ModelID']])
M=pd.read_csv(D+'Model.csv').set_index('ModelID')
h=pd.read_csv(D+'CRISPRGeneEffect.csv',nrows=0)
E=pd.read_csv(D+'CRISPRGeneEffect.csv',index_col=0,dtype={c:np.float32 for c in h.columns[1:]})
mm=M.loc[sorted(set(M.index)&set(g.index))]
mel=set(mm.index[mm.OncotreeLineage.astype(str).str.contains('Skin',case=False)])
A=sorted(mel&v600e&set(g.index));B=sorted((mel-v600e-braf_other)&set(g.index))
print('raw-count melanoma/skin V600E',len(A),'BRAF WT',len(B))
for col in ['braf','common_essential','nonessential']:
    x,y=g.loc[A,col].dropna(),g.loc[B,col].dropna()
    u,p=stats.mannwhitneyu(x,y)
    print(' RAW GUIDE LFC',col,'V600E median',round(x.median(),3),'WT',round(y.median(),3),
          'difference',round(x.median()-y.median(),3),'MW p',f'{p:.3g}','rank-biserial',round(2*u/(len(x)*len(y))-1,3))
shared=sorted(set(g.index)&set(E.index))
r,p=stats.pearsonr(g.loc[shared,'braf'],E.loc[shared,'BRAF (673)'])
print('VALIDATION own raw BRAF guide LFC vs DepMap Chronos BRAF effect across',len(shared),'models: Pearson r',round(r,3),f'p {p:.3g}')
# guide-level check
bg=lfc.loc[braf_guides,[c for c in df.index if c in lfc.columns]]
print('BRAF guides used',len(braf_guides),'median per-guide LFC in V600E screens',
      round(float(np.nanmedian(bg[[c for c in bg.columns if model.get(c) in set(A)]].values)),3),
      'in WT screens',round(float(np.nanmedian(bg[[c for c in bg.columns if model.get(c) in set(B)]].values)),3))
g.to_csv('/app/analysis/tables/raw_crispr_model_lfc.csv')
json.dump({'n_guides':int(len(G)),'n_screens':len(cols),'n_models':int(len(g)),'n_A':len(A),'n_B':len(B),
 'braf':{'median_v600e':float(g.loc[A,'braf'].median()),'median_wt':float(g.loc[B,'braf'].median()),
  'p':float(stats.mannwhitneyu(g.loc[A,'braf'].dropna(),g.loc[B,'braf'].dropna())[1]),
  'rb':float(2*stats.mannwhitneyu(g.loc[A,'braf'].dropna(),g.loc[B,'braf'].dropna())[0]/(len(A)*len(B))-1)},
 'common_essential_median_lfc':float(g.common_essential.median()),'nonessential_median_lfc':float(g.nonessential.median()),
 'validation_r':float(r),'validation_p':float(p)},open('/app/analysis/tables/raw_crispr_results.json','w'),indent=1)

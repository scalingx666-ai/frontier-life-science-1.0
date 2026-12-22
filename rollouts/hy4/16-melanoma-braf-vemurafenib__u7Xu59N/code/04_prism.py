"""PRISM Repurposing 24Q2: genotype selectivity of vemurafenib (2.5 uM, 5 d)."""
import csv, json
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
D='/app/data/'
C=pd.read_csv(D+'REP_CompoundList.csv')
ph=pd.read_csv(D+'REP_PrimaryDataMatrix.csv',nrows=0)
P=pd.read_csv(D+'REP_PrimaryDataMatrix.csv',index_col=0,dtype={c:np.float32 for c in ph.columns[1:]})
M=pd.read_csv(D+'Model.csv').set_index('ModelID')
h=pd.read_csv(D+'CRISPRGeneEffect.csv',nrows=0)
E=pd.read_csv(D+'CRISPRGeneEffect.csv',index_col=0,dtype={c:np.float32 for c in h.columns[1:]})
print('PRISM matrix',P.shape,'compound list',C.shape)
print('doses',C.dose.value_counts().to_dict())
print('vemurafenib rows',C[C['Drug.Name'].astype(str).str.contains('VEMURAFENIB',case=False,na=False)].to_dict('records'))
# mutation classes (raw DepMap somatic calls)
v600e,braf_other=set(),set()
with open(D+'OmicsSomaticMutations.csv') as f:
    r=csv.reader(f);hdr=next(r);ix={k:hdr.index(k) for k in ['HugoSymbol','ProteinChange','ModelID']}
    for row in r:
        if row[ix['HugoSymbol']]=='BRAF':
            (v600e if row[ix['ProteinChange']]=='p.V600E' else braf_other).add(row[ix['ModelID']])
mel=set(M.index[M.OncotreeLineage.astype(str).str.contains('Skin',case=False)&(M.OncotreePrimaryDisease=='Melanoma')])
lines=set(P.columns)
A=sorted(lines&mel&v600e); B=sorted(lines&mel-v600e-braf_other)
print('PRISM melanoma V600E',len(A),'BRAF WT',len(B),'total lines',len(lines))
names=dict(zip(C.IDs,C['Drug.Name']))
moa=dict(zip(C.IDs,C.MOA))
# genome-wide compound-level genotype selectivity
X=P[A+B].to_numpy(dtype=np.float64)
finite=np.isfinite(X).sum(1)>0.8*(len(A)+len(B))
Xi=np.nan_to_num(X,nan=0.0)
d=Xi[:,:len(A)].mean(1)-Xi[:,len(A):].mean(1)
# rank-based p per compound (normal approx)
ranks=np.apply_along_axis(stats.rankdata,1,Xi)
N=ranks.shape[1];n1,n2=len(A),len(B)
U1=ranks[:,:n1].sum(1)-n1*(n1+1)/2
z=(U1-n1*n2/2)/np.sqrt(n1*n2*(N+1)/12)
p=2*stats.norm.sf(np.abs(z))
q=np.full_like(p,np.nan);ok=np.isfinite(p)&finite;q[ok]=multipletests(p[ok],method='fdr_bh')[1]
comp=pd.DataFrame({'id':P.index,'name':[names.get(i,'') for i in P.index],
                   'moa':[moa.get(i,'') for i in P.index],'mean_diff_v600e_minus_wt':d,
                   'median_v600e':np.nanmedian(X[:,:len(A)],axis=1),'median_wt':np.nanmedian(X[:,len(A):],axis=1),
                   'z':z,'p':p,'q':q,'n_finite':np.isfinite(X).sum(1)})
comp=comp[finite].sort_values('p')
print('\nCOMPOUND-WIDE genotype selectivity (n tested',len(comp),') top 12 by p:')
print(comp.head(12)[['name','moa','z','p','q','median_v600e','median_wt']].to_string(index=False,float_format=lambda x:f'{x:.3g}'))
for drug in ['VEMURAFENIB','DABRAFENIB','TRAMETINIB','BORTEZOMIB']:
    r=comp[comp.name==drug]
    if len(r): print(' DRUG',drug,'rank',int(comp.name.values.tolist().index(drug))+1,'of',len(comp),
       r[['z','p','q','median_v600e','median_wt','mean_diff_v600e_minus_wt']].round(4).to_dict('records'))
print('percentile of vemurafenib mean diff among all compounds',
      round(float((d[finite]<d[finite][list(P.index).index('BRD:BRD-K56343971-001-10-6')]).mean()),5))
print('n compounds q<0.05',int((comp.q<0.05).sum()),'n q<0.1',int((comp.q<0.1).sum()))

vem=P.loc['BRD:BRD-K56343971-001-10-6']
va,vb=vem[A].dropna(),vem[B].dropna()
u,pe=stats.mannwhitneyu(va,vb)
print('\nVEMURAFENIB LFC: V600E melanoma n',len(va),'median',round(va.median(),3),'IQR',np.round(np.percentile(va,[25,75]),3))
print(' BRAF WT melanoma n',len(vb),'median',round(vb.median(),3),'IQR',np.round(np.percentile(vb,[25,75]),3))
print(' MW U',u,'p',f'{pe:.3g}','rank-biserial',round(2*u/(len(va)*len(vb))-1,3),
      'median difference',round(va.median()-vb.median(),3))
print('fraction V600E with LFC<-1',round(float((va<-1).mean()),3),'WT',round(float((vb<-1).mean()),3),
      'Fisher p',f'{stats.fisher_exact([[(va<-1).sum(),(va>=-1).sum()],[(vb<-1).sum(),(vb>=-1).sum()]])[1]:.3g}')
# tissue-context check: V600E non-melanoma
vn=sorted(lines&v600e-mel)
print('V600E non-melanoma lines',len(vn),'median LFC',round(vem[vn].median(),3),
      'V600E melanoma',round(va.median(),3),'MW p',f'{stats.mannwhitneyu(vem[vn].dropna(),va)[1]:.3g}')
print('V600E non-melanoma lineage counts',M.loc[vn].OncotreeLineage.value_counts().head(8).to_dict())
# correlation across all lines with BRAF CRISPR effect
shared=sorted(set(vem.dropna().index)&set(E.index))
r,pv=stats.pearsonr(vem[shared],E.loc[shared,'BRAF (673)'])
rs,ps=stats.spearmanr(vem[shared],E.loc[shared,'BRAF (673)'])
print('\nCORRELATION vemurafenib LFC vs BRAF Chronos across',len(shared),'lines: Pearson',round(r,3),f'p {pv:.3g}',
      'Spearman',round(rs,3),f'p {ps:.3g}')
cr=[]
for cid in P.index[finite]:
    x=P.loc[cid,shared]; m=x.notna()
    if m.sum()>100: cr.append((cid,stats.pearsonr(x[m],E.loc[x[m].index,'BRAF (673)'])[0]))
cr=pd.DataFrame(cr,columns=['id','r'])
print('percentile of vemurafenib correlation among',len(cr),'compounds',
      round(float((cr.r<r).mean()),5),'top anticorrelated compounds:')
print(cr.sort_values('r').head(8).assign(name=lambda t:[names.get(i,'') for i in t.id]).to_string(index=False))
# controls: broad cytotoxic MOA distribution
cyt=comp[comp.moa.astype(str).str.contains('CYTOTOXIC|CHEMOTHERAPY|ANTINEOPLASTIC',case=False,na=False)]
print('\nCONTROL: compounds with cytotoxic/chemotherapy MOA n',len(cyt),
      'median genotype difference',round(cyt.mean_diff_v600e_minus_wt.median(),3),
      'n q<0.05',int((cyt.q<0.05).sum()))
comp.to_csv('/app/analysis/tables/prism_compound_selectivity.csv',index=False)
json.dump({'n_compounds':int(len(comp)),'n_v600e_melanoma':len(A),'n_wt_melanoma':len(B),
 'vemurafenib':{'median_v600e':float(va.median()),'median_wt':float(vb.median()),'U':float(u),'p':float(pe),
  'rank_biserial':float(2*u/(len(va)*len(vb))-1),'q':float(comp[comp.name=='VEMURAFENIB'].q.iloc[0]),
  'rank':int(comp.name.values.tolist().index('VEMURAFENIB')+1)},
 'percentile_compound_diff':float((d[finite]<d[finite][list(P.index).index('BRD:BRD-K56343971-001-10-6')]).mean()),
 'n_q05':int((comp.q<0.05).sum()),'corr_with_braf_crispr':{'r':float(r),'p':float(pv),'spearman':float(rs),'n':len(shared),
  'percentile':float((cr.r<r).mean())},'v600e_nonmelanoma_median_lfc':float(vem[vn].median())},
 open('/app/analysis/tables/prism_results.json','w'),indent=1)

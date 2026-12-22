"""DepMap 24Q2 genome-wide CRISPR (Chronos) dependency vs BRAF V600E genotype."""
import csv, json, time
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
D='/app/data/'
h=pd.read_csv(D+'CRISPRGeneEffect.csv',nrows=0)
E=pd.read_csv(D+'CRISPRGeneEffect.csv',index_col=0,dtype={c:np.float32 for c in h.columns[1:]})
M=pd.read_csv(D+'Model.csv').set_index('ModelID')
print('effects',E.shape,'models',M.shape)
print('skin lineage values',M.OncotreeLineage.value_counts().head(12).to_dict())
print('skin primary diseases',M[M.OncotreeLineage.astype(str).str.contains('Skin',case=False)].OncotreePrimaryDisease.value_counts().head(10).to_dict())

# --- mutation classes from raw DepMap WES/WGS calls ---
v600e, braf_other, nras_hot, kras_hot, nf1, kit=set(),set(),set(),set(),set(),set()
with open(D+'OmicsSomaticMutations.csv') as f:
    r=csv.reader(f); hdr=next(r); ix={k:hdr.index(k) for k in ['HugoSymbol','ProteinChange','ModelID','MolecularConsequence','AF','Hotspot']}
    for row in r:
        g,pc,mid=row[ix['HugoSymbol']],row[ix['ProteinChange']],row[ix['ModelID']]
        if g=='BRAF':
            if pc=='p.V600E': v600e.add(mid)
            else: braf_other.add(mid)
        elif g=='NRAS' and (pc.startswith('p.Q61') or pc.startswith('p.G12') or pc.startswith('p.G13')): nras_hot.add(mid)
        elif g in ('KRAS','HRAS') and (pc.startswith('p.Q61') or pc.startswith('p.G12') or pc.startswith('p.G13')): kras_hot.add(mid)
        elif g=='NF1' and ('frameshift' in row[ix['MolecularConsequence']] or 'stop_gained' in row[ix['MolecularConsequence']] or 'splice' in row[ix['MolecularConsequence']]): nf1.add(mid)
        elif g=='KIT': kit.add(mid)
print('mutation classes: V600E',len(v600e),'other BRAF',len(braf_other),'NRAS hot',len(nras_hot),
      'RAS other hot',len(kras_hot),'NF1 LoF',len(nf1),'KIT',len(kit))
common=set(E.index)&set(M.index)
mel=set(M.loc[list(common)].index[M.loc[list(common)].OncotreeLineage.astype(str).str.contains('Skin',case=False)])
mel_cut=set(M.loc[list(mel)].index[M.loc[list(mel)].OncotreePrimaryDisease.astype(str).str.contains('Cutaneous Melanoma',case=False)])
print('models with effects',len(common),'skin/melanoma lineage',len(mel),'cutaneous melanoma',len(mel_cut))
A=sorted(mel & v600e); B=sorted(mel - v600e - braf_other)
print('melanoma BRAF V600E',len(A),'melanoma BRAF WT',len(B))
print('V600E lines by lineage',M.loc[A].OncotreePrimaryDisease.value_counts().to_dict())

# control gene sets
ce=set(pd.read_csv(D+'AchillesCommonEssentialControls.csv').Gene)
ne=set(pd.read_csv(D+'AchillesNonessentialControls.csv').Gene)
print('control genes: common essential',len(ce),'nonessential',len(ne))
for nm,gs in [('common_essential',ce),('nonessential',ne)]:
    cols=[c for c in E.columns if c in gs]
    med=E[cols].median(axis=0)
    print(' CONTROL',nm,'n genes',len(cols),'median gene effect across lines: median',round(float(med.median()),3),
          'IQR',np.round(np.percentile(med.dropna(),[25,75]),3))

# --- genome-wide differential dependency (Mann-Whitney rank normal approx w/ tie correction) ---
X=E.loc[A+B].to_numpy(dtype=np.float64)
ranks=np.apply_along_axis(stats.rankdata,0,X)
n1,n2=len(A),len(B)
U1=ranks[:n1].sum(0)-n1*(n1+1)/2
mu=n1*n2/2
N=n1+n2
# tie-corrected variance
_,counts=np.zeros(0),None
tie=np.zeros(X.shape[1])
for j in range(X.shape[1]):
    _,c=np.unique(X[:,j],return_counts=True); tie[j]=(c**3-c).sum()
var=n1*n2/12*((N+1)-tie/(N*(N-1)))
z=(U1-mu)/np.sqrt(var)
p=2*stats.norm.sf(np.abs(z))
finite=np.isfinite(p)
q=np.full_like(p,np.nan)
q[finite]=multipletests(p[finite],method='fdr_bh')[1]
print('genes tested (finite p)',int(finite.sum()),'of',len(p))
res=pd.DataFrame({'gene':E.columns,'U':U1,'z':z,'p':p,'q':q,
   'rank_biserial':2*U1/(n1*n2)-1,
   'median_V600E':np.nanmedian(X[:n1],axis=0),'median_WT':np.nanmedian(X[n1:],axis=0)})
res['med_diff']=res.median_V600E-res.median_WT
res=res.sort_values('p',na_position='last')
print('\nGENOME-WIDE differential dependency V600E melanoma vs BRAF-WT melanoma')
print('top 15 genes by p:')
print(res.head(15)[['gene','z','p','q','rank_biserial','median_V600E','median_WT']].to_string(index=False,float_format=lambda x:f'{x:.3g}'))
for g in ['BRAF (673)','MAP2K1 (5604)','MAP2K2 (5605)','MAPK1 (5594)','MAPK3 (5595)','NRAS (4893)','KRAS (3845)','RAF1 (5894)']:
    row=res[res.gene==g]
    print(' GENE',g,'rank',int(res.gene.values.tolist().index(g))+1,'of',len(res),
          row[['z','p','q','rank_biserial','median_V600E','median_WT']].round(4).to_dict('records'))
print('n genes q<0.05',int((res.q<0.05).sum()),'n q<0.1',int((res.q<0.1).sum()))
print('genomic inflation factor lambda (median z^2 / 0.455)',round(float(np.nanmedian(z[np.isfinite(z)]**2)/0.455),3))
for nm,gs in [('common_essential',ce),('nonessential',ne)]:
    sub=res[res.gene.isin(gs)]
    print(' CONTROL differential',nm,'n',len(sub),'median |z|',round(float(sub.z.abs().median()),3),
          'n q<0.05',int((sub.q<0.05).sum()),'frac',round(float((sub.q<0.05).mean()),3))
# exact Mann-Whitney on BRAF
braf=E.loc[A,'BRAF (673)']; brafwt=E.loc[B,'BRAF (673)']
u,pe=stats.mannwhitneyu(braf,brafwt,alternative='two-sided')
print('\nBRAF exact MW U',u,'p',f'{pe:.3g}','median V600E',round(braf.median(),3),'WT',round(brafwt.median(),3),
      'rank-biserial',round(2*u/(len(A)*len(B))-1,3))
print('fraction V600E with BRAF effect<-0.5',round(float((braf<-0.5).mean()),3),
      'WT',round(float((brafwt<-0.5).mean()),3),
      'Fisher p',f'{stats.fisher_exact([[(braf<-0.5).sum(),(braf>=-0.5).sum()],[(brafwt<-0.5).sum(),(brafwt>=-0.5).sum()]])[1]:.3g}')
# label permutation null for BRAF effect
rng=np.random.default_rng(1); pool=E.loc[A+B,'BRAF (673)'].to_numpy(); obs=braf.median()-brafwt.median()
null=np.array([np.median(pool[rng.permutation(len(pool))[:n1]])-np.median(pool[rng.permutation(len(pool))[n1:]]) for _ in range(2000)])
# better: single permutation per iteration
null=np.array([np.median((q:=pool[rng.permutation(len(pool))])[:n1])-np.median(q[n1:]) for _ in range(5000)])
print('PERMUTATION null median BRAF diff: mean',round(null.mean(),3),'sd',round(null.std(),3),
      'obs',round(obs,3),'empirical p',round(float((null<=obs).mean()),5))

# --- co-dependency of BRAF with MAPK pathway genes across all lines ---
br=E['BRAF (673)']
cors=E.apply(lambda c: br.corr(c))
print('\nCO-DEPENDENCY Pearson r with BRAF effect across',len(E),'lines')
for g in ['MAP2K1 (5604)','MAP2K2 (5605)','MAPK1 (5594)','MAPK3 (5595)','RAF1 (5894)','NRAS (4893)','KRAS (3845)']:
    print(' ',g,round(float(cors[g]),3))
v=cors.dropna().values
for g in ['MAP2K1 (5604)','MAPK1 (5594)','MAPK3 (5595)']:
    print(' percentile of',g,round(float((v<cors[g]).mean()),4),'of',len(v))
res.to_csv('/app/analysis/tables/depmap_genomewide_dependency.csv',index=False)
json.dump({'n_models':len(common),'n_melanoma':len(mel),'n_v600e_melanoma':len(A),'n_wt_melanoma':len(B),
 'n_v600e_all':len(v600e),'braf_rank':int(res.gene.values.tolist().index('BRAF (673)')+1),'n_genes':len(res),
 'braf':{'z':float(res[res.gene=='BRAF (673)'].z.iloc[0]),'p':float(res[res.gene=='BRAF (673)'].p.iloc[0]),
   'q':float(res[res.gene=='BRAF (673)'].q.iloc[0]),'rb':float(res[res.gene=='BRAF (673)'].rank_biserial.iloc[0]),
   'median_v600e':float(braf.median()),'median_wt':float(brafwt.median()),'exact_p':float(pe)},
 'lambda':float(np.nanmedian(z[np.isfinite(z)]**2)/0.455),'n_q05':int((res.q<0.05).sum()),
 'permutation_p':float((null<=obs).mean()),'codependency':{g:float(cors[g]) for g in ['MAP2K1 (5604)','MAP2K2 (5605)','MAPK1 (5594)','MAPK3 (5595)','RAF1 (5894)','NRAS (4893)','KRAS (3845)']}},
 open('/app/analysis/tables/depmap_results.json','w'),indent=1)

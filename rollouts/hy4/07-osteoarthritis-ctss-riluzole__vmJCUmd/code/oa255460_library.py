import numpy as np,pandas as pd,itertools
from scipy import stats
from statsmodels.stats.multitest import multipletests
d='/app/analysis/oa255460'
G=pd.read_csv(d+'/selected_genes.txt',header=None)[0].tolist(); cols=pd.read_csv(d+'/matrix_columns.txt',header=None)[0].tolist()
M=np.load(d+'/selected_counts.npy'); meta=pd.read_csv(d+'/metadata.csv',index_col=0).loc[cols].copy()
tot=meta.nCount_RNA.to_numpy(float); meta['Cell_Type']=meta.celltype.astype(str); meta['Library']=meta.ID.astype(str); meta['Disease']=meta.trait.astype(str); meta['group']=meta.group.astype(str)
meta['Donor']=meta.Library.str.extract(r'^(OA\d+|C\d+)')[0]
print('libraries',meta.Library.nunique(),'donors',meta.Donor.nunique(),'disease',meta.Disease.value_counts().to_dict(),'group',meta['group'].value_counts().to_dict())
gi={g:i for i,g in enumerate(G)}
ecmcat=[g for g in ['MMP1','MMP3','MMP13','ADAMTS4','ADAMTS5','COL10A1','MMP14','MMP2','MMP9'] if g in gi]
ana=[g for g in ['SOX9','COL2A1','ACAN','PRG4','COMP','COL9A1','COL11A1','COL11A2'] if g in gi]
infl=[g for g in ['IL1B','TNF','CXCL8','CCL2','CD14','LYZ','CD68','PTPRC','CHI3L1','CHI3L2'] if g in gi]
keys=meta[['Library','Cell_Type','Disease','group','Donor']].reset_index(drop=True)
rows=[]
for (lib,ct),idx in keys.groupby(['Library','Cell_Type']).indices.items():
    total=tot[idx].sum(); r=dict(Library=lib,Cell_Type=ct,Disease=keys.Disease.iloc[idx[0]],group=keys.group.iloc[idx[0]],Donor=keys.Donor.iloc[idx[0]],n_cells=len(idx))
    for g in G: r[g]=M[gi[g],idx].sum()/max(total,1)*1e6
    rows.append(r)
P=pd.DataFrame(rows)
for name,gs in [('ECMcat',ecmcat),('anabolic',ana),('inflammatory',infl)]:
    x=np.log2(P[gs]+1); P[name]=((x-x.mean())/x.std()).mean(1)
P['CTSS_logCPM']=np.log2(P.CTSS+1)
P.to_csv(d+'/library_pseudobulk.csv',index=False)
print('pseudobulk',P.shape,'libraries',P.Library.nunique(),'celltypes',P.Cell_Type.nunique())
print('\nCTSS CPM per library (mean over celltypes)\n',P.groupby(['Disease','group','Library']).CTSS.mean().round(2).to_string())
# celltype-equalized library means for CTSS and modules
W=P.pivot_table(index='Library',columns='Cell_Type',values='CTSS_logCPM')
libmeta=P.groupby('Library')[['Disease','group','Donor']].first().loc[W.index]
stat=W.mean(1)
print('\ncelltype-equalized CTSS logCPM mean: control',stat[libmeta.Disease=='Control'].round(3).to_dict(),'OA',stat[libmeta.Disease=='OA'].mean().round(3),'OA range',stat[libmeta.Disease=='OA'].min().round(3),stat[libmeta.Disease=='OA'].max().round(3))
labs=(libmeta.Disease=='OA').to_numpy(); obs=stat[labs].mean()-stat[~labs].mean()
libs=np.array(W.index); perms=[]
for c in itertools.combinations(range(len(libs)),(~labs).sum()):
    l=np.ones(len(libs),bool); l[list(c)]=False; perms.append(stat[l].mean()-stat[~l].mean())
pperm=(np.abs(perms)>=abs(obs)-1e-12).mean()
print('exact library-label permutation OA-control statistic',round(obs,4),'p',pperm,'n_perms',len(perms))
# InfC per library
I=P[P.Cell_Type=='InfC'].set_index('Library')
print('\nInfC CTSS CPM by library\n',I[['Disease','group','n_cells','CTSS','CTSS_logCPM','ECMcat','anabolic','inflammatory']].round(3).to_string())
# paired WB vs NWB per 8 OA donors: celltype-equalized CTSS and modules
for var in ['CTSS_logCPM','ECMcat','anabolic','inflammatory']:
    Q=P[P.Disease=='OA'].pivot_table(index=['Donor','group'],columns='Cell_Type',values=var).mean(1).unstack('group').dropna()
    diff=Q.WB-Q.NWB; w,pw=stats.wilcoxon(diff); t,pt=stats.ttest_1samp(diff,0)
    print('paired WB-NWB',var,'n',len(diff),'mean diff',round(diff.mean(),3),'WB>NWB',int((diff>0).sum()),'wilcoxon p',round(pw,4),'t p',round(pt,4),'per donor',diff.round(3).to_dict())
# pseudobulk CTSS correlation with modules, with within-donor/celltype residualization
import statsmodels.formula.api as smf
for var in ['ECMcat','anabolic','inflammatory']:
    r,p=stats.spearmanr(P.CTSS_logCPM,P[var])
    m=smf.ols('CTSS_logCPM ~ '+var+' + C(Donor) + C(Cell_Type)',data=P).fit()
    print('pseudobulk correlation',var,'rho',round(r,4),'p',p,'fixed-effect coef',round(m.params[var],4),'p',m.pvalues[var],'R2',round(m.rsquared,3))
# ECM degradation phenotype check: OA vs control, WB vs NWB
print('\nmodule means by disease/group\n',P.groupby(['Disease','group'])[['CTSS','ECMcat','anabolic','inflammatory']].mean().round(3).to_string())

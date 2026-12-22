"""Additional controls: genotype vs lineage, somatic status, WT-line drug effects."""
import csv, glob
import numpy as np, pandas as pd
from scipy import stats
D='/app/data/'
h=pd.read_csv(D+'CRISPRGeneEffect.csv',nrows=0)
E=pd.read_csv(D+'CRISPRGeneEffect.csv',index_col=0,dtype={c:np.float32 for c in h.columns[1:]})
M=pd.read_csv(D+'Model.csv').set_index('ModelID')
v600e,braf_other=set(),set()
with open(D+'OmicsSomaticMutations.csv') as f:
    r=csv.reader(f);hd=next(r);ix={k:hd.index(k) for k in ['HugoSymbol','ProteinChange','ModelID']}
    for row in r:
        if row[ix['HugoSymbol']]=='BRAF':(v600e if row[ix['ProteinChange']]=='p.V600E' else braf_other).add(row[ix['ModelID']])
mm=M.loc[sorted(set(M.index)&set(E.index))]
mel=set(mm.index[mm.OncotreeLineage.astype(str).str.contains('Skin',case=False)&(mm.OncotreePrimaryDisease=='Melanoma')])
for label,group in [('all lineages',set(E.index)),('melanoma',mel),('non-melanoma',set(E.index)-mel)]:
    a=sorted(group&v600e);b=sorted(group-v600e-braf_other)
    if len(a)<3 or len(b)<3:continue
    x,y=E.loc[a,'BRAF (673)'].dropna(),E.loc[b,'BRAF (673)'].dropna()
    u,p=stats.mannwhitneyu(x,y)
    print('CRISPR',label,'V600E n',len(x),'median',round(x.median(),3),'WT n',len(y),'median',round(y.median(),3),
          'p',f'{p:.3g}','rank-biserial',round(2*u/(len(x)*len(y))-1,3))
# GDC V600E calls: somatic status + VAF distribution
cols=['Hugo_Symbol','Chromosome','Start_Position','Reference_Allele','Tumor_Seq_Allele2','Mutation_Status','t_alt_count','t_ref_count','Tumor_Sample_Barcode','gnomAD_AF']
fr=[]
for f in glob.glob(D+'maf/*/*.maf.gz'):
    d=pd.read_csv(f,sep='\t',comment='#',usecols=cols,dtype=str,low_memory=False)
    fr.append(d[(d.Chromosome=='chr7')&(d.Start_Position=='140753336')&(d.Tumor_Seq_Allele2=='T')])
v=pd.concat(fr)
print('\nGDC V600E-equivalent calls',len(v),'Mutation_Status',v.Mutation_Status.value_counts().to_dict())
va=(pd.to_numeric(v.t_alt_count)/(pd.to_numeric(v.t_alt_count)+pd.to_numeric(v.t_ref_count)))
print('VAF quartiles',np.round(np.percentile(va.dropna(),[10,25,50,75,90]),3),
      'fraction VAF>0.3',round(float((va>0.3).mean()),3))
# WT-melanoma PRISM vemurafenib effect relative to all compounds
ph=pd.read_csv(D+'REP_PrimaryDataMatrix.csv',nrows=0)
P=pd.read_csv(D+'REP_PrimaryDataMatrix.csv',index_col=0,dtype={c:np.float32 for c in ph.columns[1:]})
C=pd.read_csv(D+'REP_CompoundList.csv');names=dict(zip(C.IDs,C['Drug.Name']))
B=sorted(set(P.columns)&mel-v600e-braf_other)
med=P[B].median(axis=1)
cid='BRD:BRD-K56343971-001-10-6'
print('\nPRISM WT-BRAF melanoma lines',len(B),'median vemurafenib LFC',round(float(med[cid]),3),
      'percentile among 6790 compounds (higher=more growth)',round(float((med<med[cid]).mean()),4),
      'median of all compounds',round(float(med.median()),3))

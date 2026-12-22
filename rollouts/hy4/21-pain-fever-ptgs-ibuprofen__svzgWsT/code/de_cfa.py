import pandas as pd,numpy as np,sqlite3,csv,glob,os,json
from scipy import stats
from statsmodels.stats.multitest import multipletests
F='/app/data/raw/biostudies/files/'
# annotation
adf=pd.read_csv(F+'A-MEXP-784.adf.txt',sep='\t',skiprows=18,low_memory=False)
print('adf shape',adf.shape,'cols',adf.columns.tolist()[:12])
c=sqlite3.connect('/app/data/raw/annot/org.Rn.eg.db/inst/extdata/org.Rn.eg.sqlite')
sym={int(i):s for i,s in c.execute('select g._id,gi.symbol from genes g join gene_info gi on g._id=gi._id')}
maps={}
for t,col in [('refseq','accession'),('ensembl','ensembl_id'),('accessions','accession')]:
    maps[t]={v:int(k) for k,v in c.execute(f'select _id,{col} from {t}')}
def to_sym(row):
    for cname,key in [('Reporter Database Entry[refseq]','refseq'),('Reporter Database Entry[embl]','accessions'),('Reporter Database Entry[ensembl]','ensembl'),('Reporter Database Entry[dfci_rgi]','accessions')]:
        v=row.get(cname)
        if isinstance(v,str) and v.strip():
            for a in v.split(';'):
                a=a.strip().split('.')[0]
                k=maps[key].get(a)
                if k and k in sym: return sym[k]
    return None
adf['sym']=adf.apply(to_sym,axis=1)
rep2sym=dict(zip(adf['Reporter Name'].astype(str),adf['sym']))
print('reporters',len(rep2sym),'with symbol',sum(v is not None for v in rep2sym.values()))
print('Ptgs2 reporters',[k for k,v in rep2sym.items() if v=='Ptgs2'][:20])
# expression
rows=list(csv.reader(open(F+'E-GEOD-24431.sdrf.txt'),delimiter='\t')); h=rows[0]
d={r[0].split()[0]:r[29] for r in rows[1:]}
ss=[]
for f in sorted(glob.glob(F+'GSM6020*_sample_table.txt')):
    g=os.path.basename(f).split('_')[0]
    x=pd.read_csv(f,sep='\t').groupby('Reporter Identifier').iloc[:,0].mean() if False else pd.read_csv(f,sep='\t').groupby('Reporter Identifier').mean(numeric_only=True).iloc[:,0]
    ss.append(x.rename(g))
M=pd.concat(ss,axis=1); M=M[[c for c in M.columns if c in d]].dropna()
L=np.log2(M.clip(lower=1))
CFA=[c for c in M.columns if 'CFA' in d[c]]; CON=[c for c in M.columns if 'control' in d[c].lower()]
print(f'=== E-GEOD-24431 rat L4/L5 DRG: CFA={len(CFA)} control={len(CON)} reporters={len(L)}; log2 quantiles',np.round(np.quantile(L.values,[0,.5,.99,1]),2))
t,p=stats.ttest_ind(L[CFA].values,L[CON].values,axis=1,equal_var=False)
lfc=L[CFA].mean(1)-L[CON].mean(1); q=multipletests(np.nan_to_num(p,nan=1),method='fdr_bh')[1]
R=pd.DataFrame({'sym':[rep2sym.get(str(i)) for i in L.index],'lfc':lfc,'p':p,'q':q},index=L.index)
R.to_csv('tables/de_E-GEOD-24431.csv')
print('q<0.05',(q<0.05).sum(),'|lfc|>1 & q<0.05',((q<0.05)&(abs(lfc)>1)).sum())
for g in ['Ptgs1','Ptgs2','Ptges','Ptges2','Ptges3','Ptger1','Ptger2','Ptger3','Ptger4','Hpgds','Tbxas1','Il1b','Il6','Tnf','Ccl2','Nfkbia','Trpv1','Scn10a','Scn9a','Calca','Actb','Gapdh']:
    for i,r in R[R.sym==g].iterrows(): print(f'  {g:9s} {i}: lfc={r.lfc:+.3f} p={r.p:.3g} q={r.q:.3g}')
# rank of Ptgs2 among all reporters
rr=R[R.sym=='Ptgs2']
if len(rr): print('Ptgs2 rank by |lfc|',int((abs(lfc)>abs(rr.lfc).max()).sum()+1),'of',len(lfc))

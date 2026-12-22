"""IL-13 stimulation of primary human airway epithelium (GSE37693, raw series matrix)."""
import gzip, sqlite3, numpy as np, pandas as pd
from scipy.stats import ttest_ind, pearsonr
from statsmodels.stats.multitest import multipletests
RAW='/app/data/raw/'
# expression matrix
lines=gzip.open(RAW+'GSE37693_series_matrix.txt.gz','rt',encoding='utf-8',errors='replace').read().splitlines()
i=lines.index('!series_matrix_table_begin')
tab=[l.split('\t') for l in lines[i+1:] if l.strip() and l.startswith('"')]
hdr=[x.strip('"') for x in tab[0]]
E=pd.DataFrame([[x.strip('"') for x in r] for r in tab[1:]],columns=hdr).set_index('ID_REF').astype(float)
print('expression matrix',E.shape)
ctl=['GSM925689','GSM925690','GSM925691','GSM925692']; il13=['GSM925693','GSM925694','GSM925695','GSM925696']
# probe -> symbol
c1=sqlite3.connect(RAW+'illuminaHumanv3.db/inst/extdata/illuminaHumanv3.sqlite')
c2=sqlite3.connect(RAW+'org.Hs.eg.db/inst/extdata/org.Hs.eg.sqlite')
g2s=dict((str(g),sym) for g,sym in c2.execute('select g.gene_id,gi.symbol from genes g join gene_info gi on g._id=gi._id'))
p2g=dict((str(a),b) for a,b in c1.execute('select probe_id,gene_id from probes'))
E['symbol']=[g2s.get(p2g.get(p),None) for p in E.index]
print('probes with symbol',E.symbol.notna().sum())
X=E[ctl+il13]
lfc=X[il13].mean(1)-X[ctl].mean(1)
t,p=ttest_ind(X[il13].values,X[ctl].values,axis=1,equal_var=False)
q=multipletests(p,method='fdr_bh')[1]
res=pd.DataFrame({'symbol':E.symbol,'lfc':lfc,'t':t,'p':p,'q':q},index=E.index)
res.to_csv('/app/analysis/tables/GSE37693_IL13_vs_control.tsv',sep='\t')
print('FDR<0.05 probes',int((q<0.05).sum()),'of',len(q),' | lfc>1 & FDR<0.05',int(((q<0.05)&(lfc>1)).sum()))
genes=['IL4R','IL13RA1','STAT6','JAK1','JAK3','SOCS1','CCL26','POSTN','CLCA1','MUC5AC','SERPINB4','ALOX15','NOS2','CCL11','CCL17','CCL22','TSLP','IL33','IL4','IL13','IL5','GATA3','ACTB','GAPDH','RPL13A','TUBB']
print('\n=== gene-level results (best probe by |t|) ===')
rows=[]
for g in genes:
    d=res[res.symbol==g]
    if len(d)==0: rows.append(dict(gene=g,probes=0)); continue
    b=d.loc[d.t.abs().idxmax()]
    rows.append(dict(gene=g,probes=len(d),probe=b.name,lfc=b.lfc,p=b.p,q=b.q,
                     mean_ctl=X.loc[b.name,ctl].mean(),mean_il13=X.loc[b.name,il13].mean()))
gdf=pd.DataFrame(rows); print(gdf.to_string(index=False,float_format=lambda x:f'{x:.4g}'))
gdf.to_csv('/app/analysis/tables/GSE37693_selected_genes.tsv',sep='\t',index=False)
# IL-13 response score and correlation with IL4R
top=res[(res.q<0.05)&(res.lfc>1)].nlargest(100,'t')
score=X.loc[top.index].mean(0)
il4r=res[res.symbol=='IL4R'].index
print('\ntop IL-13-induced probes used for score',len(top))
if len(il4r):
    v=X.loc[il4r[0]]
    print('IL4R probe',il4r[0],'values',v.round(3).to_dict())
    print('corr(IL4R, IL13-response score)',pearsonr(v.values,score.values))
    print('score control mean',score[ctl].mean(),'IL13 mean',score[il13].mean(),
          'diff',score[il13].mean()-score[ctl].mean(),'Welch p',ttest_ind(score[il13],score[ctl],equal_var=False).pvalue)

"""Antigen-specificity controls for trastuzumab engagement.
GSE141352: 132 raw count files, 4 gastric lines, untreated / EGF / cetuximab (anti-EGFR
control antibody) / trastuzumab / afatinib (HER2 TKI) / combinations, 4h and 24h, triplicates.
GSE163490: 48 miRNA arrays, 4 HER2+ breast lines, control/trastuzumab/lapatinib/combination.
"""
import json, gzip, glob, os, warnings
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings('ignore')
D='/app/data/'; OUT='/app/analysis/outputs/'
res={}

# gene symbol map from GSE284388 annotation
ann=pd.read_excel(D+'GSE284388_RSEM_expected_counts.xlsx',sheet_name='Sheet1',usecols=['ENSEMBL','SYMBOL'])
emap=dict(zip(ann.ENSEMBL.astype(str),ann.SYMBOL.fillna(ann.ENSEMBL).astype(str)))
files=sorted(glob.glob(D+'geo141352/*.txt.gz'))
def parse(fn):
    d=pd.read_csv(fn,sep='\t',skiprows=0)
    if 'Counts' in d.columns:
        s=pd.Series(d['Counts'].values,index=d[d.columns[0]].astype(str))
    else:
        s=pd.Series(d.iloc[:,1].values,index=d.iloc[:,0].astype(str))
    s.index=[emap.get(i.split('.')[0],i.split('.')[0]) for i in s.index]
    return s.groupby(level=0).sum()
counts=pd.concat({os.path.basename(f).replace('.txt.gz',''):parse(f) for f in files},axis=1).fillna(0)
res['GSE141352']={'n_samples':counts.shape[1],'n_genes':counts.shape[0]}
# CPM normalisation and log transform
cpm=counts/counts.sum(axis=0)*1e6
L=np.log2(cpm+1)
# sample parsing
meta=[]
for c in L.columns:
    p=c.split('_'); gsm=p[0]; line=p[1]; t=p[2]; tr=p[3]; rep=p[4] if len(p)>4 else '1'
    meta.append(dict(sample=c,gsm=gsm,line=line,time=t,treat=tr))
M=pd.DataFrame(meta).set_index('sample')
res['GSE141352']['lines']=M.line.value_counts().to_dict()
res['GSE141352']['treatments']=M.treat.value_counts().to_dict()
# ERBB2 / EGFR baseline expression by line (untreated, both times)
base=M[(M.treat=='unb')]
res['GSE141352']['baseline_log2CPM']={g:{ln:float(L.loc[g,base[base.line==ln].index].mean()) for ln in sorted(M.line.unique())} for g in ['ERBB2','EGFR','ERBB3','MKI67']}

def de(a,b):
    x=L[a].values; y=L[b].values
    t,p=stats.ttest_ind(x,y,axis=1,equal_var=False); p=np.nan_to_num(p,nan=1.0)
    q=multipletests(p,method='fdr_bh')[1]
    return pd.DataFrame({'lfc':x.mean(axis=1)-y.mean(axis=1),'p':p,'q':q},index=L.index)

res['GSE141352']['DE_by_line_time_treatment']={}; sigs={}
for line in sorted(M.line.unique()):
    for time in ['4h','24h']:
        sub=M[(M.line==line)&(M.time==time)]
        un=list(sub[sub.treat=='unb'].index)
        if len(un)<2: continue
        for tr in ['Tra','Cet','Afa','EGF','Tra+Afa']:
            tt=list(sub[sub.treat==tr].index)
            if len(tt)<2: continue
            d=de(tt,un)
            res['GSE141352']['DE_by_line_time_treatment'][f'{line}_{time}_{tr}']={'n_treat':len(tt),'n_ctrl':len(un),
              'DE_q<0.05':int((d.q<0.05).sum()),'median_abs_lfc':float(d.lfc.abs().median()),'sd_lfc':float(d.lfc.std())}
            sigs[f'{line}_{time}_{tr}']=d['lfc']
# permutation null for Tra vs untreated in N87 24h
rng=np.random.default_rng(0); sub=M[(M.line=='N87')&(M.time=='24h')]
allc=list(sub[sub.treat.isin(['unb','Tra'])].index); labs=np.array([1 if 'Tra' in M.loc[c,'treat'] else 0 for c in allc])
nulls=[]
for k in range(20):
    pl=rng.permutation(labs); t2=[c for c,v in zip(allc,pl) if v]; u2=[c for c,v in zip(allc,pl) if not v]
    nulls.append(int((de(t2,u2).q<0.05).sum()))
res['GSE141352']['N87_24h_Tra_permutation_null']={'null_DE_mean':float(np.mean(nulls)),'null_DE_max':int(np.max(nulls)),
    'observed':res['GSE141352']['DE_by_line_time_treatment'].get('N87_24h_Tra',{}).get('DE_q<0.05')}
# convergence: trastuzumab vs afatinib (HER2 pathway) and vs cetuximab (control antibody)
res['GSE141352']['signature_concordance']={}
for line in sorted(M.line.unique()):
    for time in ['4h','24h']:
        a=f'{line}_{time}_Tra'; b=f'{line}_{time}_Afa'; c=f'{line}_{time}_Cet'
        if a in sigs and b in sigs and c in sigs:
            x,y,z=sigs[a].align(sigs[b],join='inner'),None,None
            x1,y1=sigs[a].align(sigs[b],join='inner'); x2,z1=sigs[a].align(sigs[c],join='inner')
            res['GSE141352']['signature_concordance'][f'{line}_{time}']={
              'pearson_Tra_vs_Afa':float(stats.pearsonr(x1,y1).statistic),
              'pearson_Tra_vs_Cet':float(stats.pearsonr(x2,z1).statistic),
              'spearman_Tra_vs_Afa':float(stats.spearmanr(x1,y1).statistic),
              'spearman_Tra_vs_Cet':float(stats.spearmanr(x2,z1).statistic)}

# GSE163490 miRNA matrix
z=open(D+'GSE163490_matrix.txt.gz','rb').read()
import io
txt=gzip.decompress(z).decode('utf-8',errors='replace')
lines=txt.split('\n')
titles=[l for l in lines if l.startswith('!Sample_title')][0].rstrip().split('\t')[1:]
titles=[t.strip('"') for t in titles]
acc=[l for l in lines if l.startswith('!Sample_geo_accession')][0].rstrip().split('\t')[1:]
beg=[i for i,l in enumerate(lines) if l.startswith('!series_matrix_table_begin')][0]
end=[i for i,l in enumerate(lines) if l.startswith('!series_matrix_table_end')][0]
tab='\n'.join(lines[beg+1:end])
mir=pd.read_csv(io.StringIO(tab),sep='\t',index_col=0)
acc=[a.strip('"') for a in acc]
titles=[t.strip('"') for t in titles]
mir=mir.rename(columns=dict(zip(acc,titles)))
# drop non-human controls and floor values (-9.969 = below detection sentinel)
hum=mir[~mir.index.str.startswith(('ebv-','hbv-','hcmv-','hiv1-','hsv','kshv','sv40','bov','mmu-'))]
hum=hum.replace(-9.969019802,np.nan)
res['GSE163490']={'shape':list(hum.shape),'n_human_miRNAs':hum.shape[0],'sample_titles':titles[:5]}
def group(line,tr): return [t for t in hum.columns if t.startswith(line+'_') and t.split('_')[1]==tr]
res['GSE163490']['effects']={}
for line in ['BT474','KPL4','SKBR3','SUM190PT']:
    ctrl=group(line,'Control')
    if not ctrl: continue
    for tr in ['Herceptin','Lapatinib','LapatinibHerceptin']:
        trt=group(line,tr)
        if not trt: continue
        d=hum[trt].mean(axis=1)-hum[ctrl].mean(axis=1)
        res['GSE163490']['effects'][f'{line}_{tr}']={'n_treat':len(trt),'n_ctrl':len(ctrl),
          'n_miRNAs_|delta|>=1':int((d.abs()>=1).sum()),'median_abs_delta':float(d.abs().median())}
        sigs[f'MIR_{line}_{tr}']=d
res['GSE163490']['concordance']={}
for line in ['BT474','KPL4','SKBR3','SUM190PT']:
    a,b,c=f'MIR_{line}_Herceptin',f'MIR_{line}_Lapatinib',f'MIR_{line}_LapatinibHerceptin'
    if a in sigs and b in sigs:
        def pr(x,y):
            ok=np.isfinite(x)&np.isfinite(y); return float(stats.pearsonr(x[ok],y[ok]).statistic)
        res['GSE163490']['concordance'][line]={'pearson_Tras_vs_Lap':pr(sigs[a].values,sigs[b].values),
          'pearson_Tras_vs_combo':pr(sigs[a].values,sigs[c].values) if c in sigs else None}

# HER2-high N87: trastuzumab alone vs afatinib / combination (no cetuximab arm in this line)
res['GSE141352']['N87_signature_concordance']={}
for time in ['4h','24h']:
    for b in ['Afa','Tra+Afa']:
        a=f'N87_{time}_Tra'; bb=f'N87_{time}_{b}'
        if a in sigs and bb in sigs:
            res['GSE141352']['N87_signature_concordance'][f'{time}_Tra_vs_{b}']={'pearson':float(stats.pearsonr(sigs[a],sigs[bb]).statistic),
              'spearman':float(stats.spearmanr(sigs[a],sigs[bb]).statistic)}
# cross-dataset: does the HER2-high gastric TKI/antibody response resemble the BT474 trastuzumab response?
try:
    prev=json.load(open(OUT+'geo_her2_perturb.json'))
    # reload BT474 trastuzumab lfc from saved script outputs would require re-running; reconstruct quickly
    import importlib.util
    x=pd.read_excel(D+'GSE158969_RSEM_expected_counts.xlsx',sheet_name='Table_S1')
    C=x.loc[:,['Control '+str(i) for i in range(1,11)]].astype(float); C.index=x['genes']
    H=x.loc[:,['Herceptin '+str(i) for i in range(1,11)]].astype(float); H.index=x['genes']
    def nl(c):
        pos=(c>0).all(axis=1); geo=np.exp(np.log(c[pos]+1e-9).mean(axis=1)); sf=(c[pos].div(geo,axis=0)).median(axis=0)
        return np.log2(c.div(sf,axis=1)+1)
    LL=nl(pd.concat([C,H],axis=1)); LL=LL[~LL.index.duplicated()]
    bt=LL[list(H.columns)].mean(axis=1)-LL[list(C.columns)].mean(axis=1)
    res['GSE141352']['cross_dataset_vs_BT474_trastuzumab']={}
    for k in ['N87_24h_Tra','N87_24h_Afa','N87_24h_Tra+Afa','MKN1_24h_Tra','MKN1_24h_Afa','Hs746T_24h_Tra']:
        if k in sigs:
            a,b2=sigs[k].align(bt,join='inner'); ok=np.isfinite(a)&np.isfinite(b2)
            res['GSE141352']['cross_dataset_vs_BT474_trastuzumab'][k]={'n_genes':int(ok.sum()),'pearson':float(stats.pearsonr(a[ok],b2[ok]).statistic)}
except Exception as e:
    res['GSE141352']['cross_dataset_error']=str(e)
json.dump(res,open(OUT+'geo_specificity.json','w'),indent=2,default=float)
for k,v in res.items(): print(k,str(v)[:3500])

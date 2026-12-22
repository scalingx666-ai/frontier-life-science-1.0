#!/usr/bin/env python3
"""Analyze raw two-color GSE7483 arrays: dye-flip controls, nifedipine and washout perturbations."""
import io,json,re,glob,os
import numpy as np,pandas as pd
from scipy.stats import pearsonr,spearmanr,binomtest

def table(path,begin,end):
    lines=open(path,errors='ignore').read().splitlines()
    a=next(i for i,l in enumerate(lines) if l.strip()==begin)
    b=next(i for i,l in enumerate(lines) if l.strip()==end)
    return pd.read_csv(io.StringIO('\n'.join(lines[a+1:b])),sep='\t',low_memory=False)

plat=table('/app/data/geo/GPL890_data.txt','!platform_table_begin','!platform_table_end')
plat['ID']=plat['ID'].astype(int)
titles=json.load(open('/app/analysis/GSE7483_sample_titles.json'))
def group(title):
    if 'SHR treated w/ nifedipine, biological' in title: return 'SHR_nifedipine'
    if 'washed out' in title: return 'SHR_wash'
    if 'WKY treated w/ angtiotensin' in title: return 'WKY_angiotensin'
    if 'SHR control' in title: return 'SHR_control'
    if 'WKY control' in title: return 'WKY_control'
    return 'other'
def info(title):
    first=title.split(';')[0]
    chan='cy5' if first.startswith('cy5:') else 'cy3'
    m=re.search(r'rep (\d+)([gr])',first)
    return chan,(m.group(1),m.group(2)) if m else ('','')
samples=[]; mats={}; orientation_checks=[]
for gsm,d in titles.items():
    path=f'/app/data/geo/{gsm}_data.txt'
    smp=table(path,'!sample_table_begin','!sample_table_end')
    smp['ID_REF']=smp['ID_REF'].astype(int)
    smp=smp.set_index('ID_REF').reindex(plat['ID'].values)
    chan,rep=info(d['title'])
    header=open(path,errors='ignore').read(1000)
    inverted='#VALUE = -(log2' in header
    expected_inverted=(chan=='cy3')
    orientation_checks.append({'gsm':gsm,'channel':chan,'header_inverted':inverted,'expected_inverted':expected_inverted,'concordant':inverted==expected_inverted})
    v=smp['VALUE']
    flagged=smp['FLAGGED'].fillna(0).astype(float)
    v=v.where(flagged==0)
    mats[gsm]=v
    samples.append({'gsm':gsm,'group':group(d['title']),'channel':chan,'rep':rep[0],'dye':rep[1],'title':d['title']})
S=pd.DataFrame(samples); M=pd.DataFrame(mats); Sidx=S.set_index('gsm'); print('features',M.shape[0],'arrays',M.shape[1],'groups',S.group.value_counts().to_dict())
# dye-flip correlation controls, paired by group + biological rep number
pairs=[]; flipped=[]
noncontrol=(plat.set_index('ID')['CONTROL_TYPE'].astype(str).str.upper()=='FALSE').reindex(M.index).fillna(False)
for (g,rep),sub in S.groupby(['group','rep']):
    if len(sub)==2 and set(sub.channel)=={'cy3','cy5'}:
        a,b=sub.gsm.tolist(); x=M[a]; y=M[b]; ok=x.notna()&y.notna()&noncontrol
        rawa=x*( -1 if Sidx.loc[a,'channel']=='cy3' else 1)
        rawb=y*( -1 if Sidx.loc[b,'channel']=='cy3' else 1)
        pairs.append({'group':g,'rep':rep,'a':a,'b':b,'pearson_oriented':pearsonr(x[ok],y[ok])[0],'pearson_unoriented_log2RoverG':pearsonr(rawa[ok],rawb[ok])[0],'n':int(ok.sum())})
        # correlation if both arrays are read in raw VALUE orientation (should be negative for dye-flip)
        va=pd.read_csv(f'/app/data/geo/{a}_data.txt',sep='\t',comment='#',skiprows=10,nrows=22575) if False else None
print('dye-flip pairs',len(pairs),'median oriented r',np.median([x['pearson_oriented'] for x in pairs]),
      'IQR',np.percentile([x['pearson_oriented'] for x in pairs],[25,75]))
# gene-level averaging of feature-level profiles
plat2=plat.set_index('ID')
valid=plat2['CONTROL_TYPE'].astype(str).str.upper().eq('FALSE') & plat2['GENE_SYMBOL'].notna()
sym=plat2.loc[valid,'GENE_SYMBOL'].astype(str)
G=M.loc[sym.index].groupby(sym.values).mean()
# average dye-flips per biological replicate
sample_level={}
for (g,rep),sub in Sidx.groupby(['group','rep']):
    cols=sub.index.tolist(); sample_level[f'{g}_rep{rep}']=G[cols].mean(1)
P=pd.DataFrame(sample_level)
gm=pd.DataFrame({g:P[[c for c in P if c.startswith(g+'_')]].mean(1) for g in S.group.unique()})
sig=gm['SHR_control']-gm['WKY_control']
nif=gm['SHR_nifedipine']-gm['SHR_control']
wash=gm['SHR_wash']-gm['SHR_nifedipine']
ang=gm['WKY_angiotensin']-gm['WKY_control']
# correlations across genes with finite values
def corr(a,b):
 ok=np.isfinite(a)&np.isfinite(b)
 return {'n_genes':int(ok.sum()),'pearson_r':float(pearsonr(a[ok],b[ok])[0]),'pearson_p':float(pearsonr(a[ok],b[ok])[1]),'spearman_r':float(spearmanr(a[ok],b[ok])[0])}
res={'n_features':M.shape[0],'n_arrays':M.shape[1],'n_genes':G.shape[0],
     'groups':S.group.value_counts().to_dict(),'dye_flip_pairs':len(pairs),'dye_flip_median_oriented_pearson_r':float(np.median([x['pearson_oriented'] for x in pairs])),'dye_flip_median_unoriented_pearson_r':float(np.median([x['pearson_unoriented_log2RoverG'] for x in pairs])),
     'dye_flip_pairs_detail':pairs,'orientation_checks':orientation_checks,'n_concordant_orientation':sum(x['concordant'] for x in orientation_checks),
     'correlations':{'hypertension_vs_nifedipine':corr(sig.values,nif.values),
                     'hypertension_vs_angiotensin':corr(sig.values,ang.values),
                     'hypertension_vs_washout':corr(sig.values,wash.values)},
     'gene_group_means':{}}
# top hypertension-signature genes
ok=np.isfinite(sig)&np.isfinite(nif)&np.isfinite(wash)&np.isfinite(ang)
top=sig[ok].abs().sort_values(ascending=False).head(500).index
def revstats(eff):
 s=sig[top]; e=eff[top]
 opp=np.sign(e)!=np.sign(s)
 frac=-e/s
 return {'n':len(top),'opposite_sign_fraction':float(opp.mean()),'binomial_p_vs_0.5':float(binomtest(int(opp.sum()),len(opp),0.5).pvalue),
   'median_fractional_reversal':float(np.median(frac.replace([np.inf,-np.inf],np.nan).dropna())),
   'mean_signature_magnitude':float(s.abs().mean()),'mean_effect_magnitude':float(e.abs().mean())}
res['top500_hypertension_genes']={'nifedipine':revstats(nif),'washout':revstats(wash),'angiotensin':revstats(ang)}
for gene in ['Cacna1c','Cacna1d','Cacna1h','Cacna1s','Myh11','Acta2','Myl9','Kcnma1','Kcnmb1','Ryr2','Atp2a2','Calm1','Camk2d','Cacnb2','Cacna2d1']:
 if gene in G.index:
  res['gene_group_means'][gene]={g:float(gm.loc[gene,g]) for g in gm}
  res['gene_group_means'][gene].update({'SHR_minus_WKY':float(sig.loc[gene]),'nifedipine_minus_SHR':float(nif.loc[gene]),
        'washout_minus_nifedipine':float(wash.loc[gene]),'angiotensin_minus_WKY':float(ang.loc[gene])})
print('\ncorrelations',json.dumps(res['correlations'],indent=2))
print('\ntop500',json.dumps(res['top500_hypertension_genes'],indent=2))
print('\nselected genes',json.dumps(res['gene_group_means'],indent=2))
G.to_csv('/app/analysis/GSE7483_gene_matrix.tsv.gz',sep='\t',compression='gzip')
gm.to_csv('/app/analysis/GSE7483_group_means.tsv',sep='\t')
json.dump(res,open('/app/analysis/geo_analysis.json','w'),indent=2)

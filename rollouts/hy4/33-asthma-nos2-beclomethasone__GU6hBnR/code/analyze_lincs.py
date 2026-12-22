import pandas as pd,numpy as np,json,glob,os,re
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

def read_cd(path):
 s=pd.read_csv(path,sep='\t',compression='infer')
 s.columns=['symbol','cd']
 s=s.dropna().drop_duplicates('symbol').set_index('symbol')['cd']
 return s

means={}
for f in glob.glob('/app/data/lincs_means/*.tsv.gz'):
 n=os.path.basename(f).replace('.tsv.gz','')
 means[n]=read_cd(f)
mat=pd.DataFrame(means)
print('consensus genes',mat.shape,'missing',mat.isna().sum().sum())
dex=mat['dexamethasone']
gr_top=dex.sort_values(ascending=False).head(100).index
rows=[]
for n in mat.columns:
 v=mat[n]; corr=v.corr(dex,method='pearson'); sp=v.corr(dex,method='spearman')
 pct=v.rank(pct=True)
 U,p=stats.mannwhitneyu(pct[gr_top],pct.drop(gr_top),alternative='greater')
 gr_auc=U/(len(gr_top)*(len(v)-len(gr_top)))
 top500=set(v.sort_values(ascending=False).head(500).index); dex500=set(dex.sort_values(ascending=False).head(500).index)
 overlap=len(top500&dex500); hyper=stats.hypergeom.sf(overlap-1,len(v),len(dex500),len(top500))
 rows.append({'compound':n,'pearson_dex':corr,'spearman_dex':sp,'NOS2_cd':v['NOS2'],'NOS2_percentile':pct['NOS2'],'FKBP5_cd':v['FKBP5'],'TSC22D3_cd':v['TSC22D3'],'GR100_AUC':gr_auc,'GR100_MWU_p':p,'top500_overlap_dex':overlap,'hyper_p':hyper})
cons=pd.DataFrame(rows).sort_values('pearson_dex',ascending=False)
print('\nCONSENSUS\n',cons.to_string(index=False,float_format=lambda x:f'{x:.6g}'))
cons.to_csv('lincs_consensus_stats.csv',index=False)

# Raw signatures and metadata
metas=[]
for fn in ['lincs_beclometasone_sigs.json','lincs_beclomethasone_dipropionate_sigs.json']:
 for x in json.load(open(fn)):
  m=x['meta']; fnm=m.get('filename','')
  if fnm.endswith('.tsv') and os.path.exists('/app/data/lincs_sigs/'+fnm): metas.append((fnm,m))
print('\nraw signature files',len(metas))
data=[]; sel=['NOS2','FKBP5','TSC22D3','PER1','ZBTB16','NR3C1','NFKBIA','IL6','PTGS2','DUOX2','POSTN','CLCA1','SERPINB2']
for fnm,m in metas:
 v=read_cd('/app/data/lincs_sigs/'+fnm)
 pct=v.rank(pct=True)
 d={'file':fnm,'drug':m.get('pert_name'),'cell':m.get('cell_line'),'time':m.get('pert_time'),'dose_text':m.get('pert_dose'),'batch':re.split(r'_6H|_24H|_3H',fnm)[0],'pubchem':m.get('pubchem_id')}
 d['dose']=float(re.search(r'([0-9.]+)\s*uM',str(m.get('pert_dose'))).group(1)) if m.get('pert_dose') else np.nan
 d['hours']=float(re.search(r'(\d+)\s*h',str(m.get('pert_time'))).group(1)) if m.get('pert_time') else np.nan
 for g in sel: d[g+'_cd']=v.get(g,np.nan); d[g+'_pct']=pct.get(g,np.nan)
 data.append(d)
raw=pd.DataFrame(data)
print('\nRAW summary by drug')
for drug,g in raw.groupby('drug'):
 print(drug,'n',len(g),'doses',sorted(g.dose.dropna().unique()),'times',sorted(g.hours.dropna().unique()),'cells',g.cell.nunique())
 for gene in ['NOS2','FKBP5','TSC22D3']:
  x=g[gene+'_cd'].dropna(); t=stats.ttest_1samp(x,0); w=stats.wilcoxon(x,alternative='two-sided'); neg=(x<0).sum(); bp=stats.binomtest(neg,len(x),0.5).pvalue
  print(' ',gene,'mean',x.mean(),'median',x.median(),'sd',x.std(),'pct_mean',g[gene+'_pct'].mean(),'negative',neg,'/',len(x),'t_p',t.pvalue,'wilcox_p',w.pvalue,'sign_p',bp)
 print(' dose Spearman NOS2',stats.spearmanr(g.dose,g.NOS2_cd,nan_policy='omit'),'FKBP5',stats.spearmanr(g.dose,g.FKBP5_cd,nan_policy='omit'))
# Mixed fixed-effect dose model on BDP only
bd=raw[raw.drug=='beclomethasone-dipropionate'].copy(); bd['logdose']=np.log10(bd.dose)
for gene in ['NOS2','FKBP5','TSC22D3']:
 fit=smf.ols(f'{gene}_cd ~ logdose + C(cell) + C(hours) + C(batch)',data=bd).fit()
 print(f'fixed-effect {gene}: logdose beta={fit.params["logdose"]:.6g}, p={fit.pvalues["logdose"]:.4g}, R2={fit.rsquared:.3f}, n={int(fit.nobs)}')
# dose-response restricted to standardized REP.A/B dose series (24h)
rep=bd[bd.batch.str.contains('REP.') & (bd.hours==24)].copy()
print('\n24h REP dose series n',len(rep),'cells',rep.cell.nunique(),'doses',sorted(rep.dose.unique()))
for gene in ['NOS2','FKBP5','TSC22D3']:
 fit=smf.ols(f'{gene}_cd ~ logdose + C(cell) + C(batch)',data=rep).fit()
 print(f'REP24 {gene}: logdose beta={fit.params["logdose"]:.6g}, p={fit.pvalues["logdose"]:.4g}, R2={fit.rsquared:.3f}, n={int(fit.nobs)}')
 print(' mean by dose:',rep.groupby('dose')[gene+'_cd'].mean().round(6).to_dict())
raw.to_csv('lincs_raw_signature_stats.csv',index=False)

#!/usr/bin/env python3
"""Wald-ratio MR from GTEx_v10 arterial CACNA1C eQTLs to BP GWAS, with LD/F-statistic controls."""
import gzip,json,math
import numpy as np, requests
from scipy.stats import chi2,norm
OFFSET=109166
cols=['molecular_trait_id','chromosome','position','ref','alt','variant','ma_samples','maf','pvalue','beta','se','type','ac','an','r2','molecular_trait_object_id','gene_id','median_tpm','rsid']
EQTL={'QTD000131':'artery_aorta','QTD000141':'artery_tibial','QTD000251':'heart_atrial_appendage'}
E={q:[dict(zip(cols,line.strip().split('\t'))) for line in open(f'/app/analysis/eqtl_CACNA1C_{q}.tsv').readlines()[1:]] for q in EQTL}
G={}
for t in ['SBP','DBP','PP']:
 rows=[]
 with gzip.open(f'/app/analysis/gwas_CACNA1C_{t}.tsv.gz','rt') as f:
  h=f.readline().rstrip().split('\t')
  for line in f:
   a=dict(zip(h,line.rstrip().split('\t')))
   rows.append({'pos37':int(a['POS']),'A1':a['A1'].upper(),'A2':a['A2'].upper(),'f1':float(a['Freq1']),'beta':float(a['Effect_mmHg']),'se':float(a['StdErr']),'p':float(a['P']),'n':int(a['N']),'marker':a['MarkerName']})
 G[t]={r['pos37']-OFFSET:r for r in rows}

def harmonize_one(eq,g):
 alleles={g['A1'],g['A2']}
 if {eq['ref'],eq['alt']}!=alleles: return None
 altfreq=float(eq['ac'])/float(eq['an']); fa=g['f1'] if g['A1']==eq['alt'] else 1-g['f1']
 if abs(altfreq-fa)>0.10: return None
 beta_g=g['beta'] if g['A1']==eq['alt'] else -g['beta']
 return {'beta_g':beta_g,'se_g':g['se'],'p_g':g['p'],'beta_e':float(eq['beta']),'se_e':float(eq['se']),'p_e':float(eq['pvalue']),'altfreq_eqtl':altfreq,'altfreq_gwas':fa}

instruments=[('QTD000131','chr12_2329644_G_A','rs1544502','artery_aorta'),
             ('QTD000131','chr12_2327671_T_C','rs3819532','artery_aorta'),
             ('QTD000141','chr12_2075394_C_T','rs2283275','artery_tibial'),
             ('QTD000141','chr12_2026321_C_T','rs11062078','artery_tibial')]
rows=[]
for q,variant,rsid,tissue in instruments:
 eq=next(x for x in E[q] if x['variant']==variant)
 pos=int(eq['position'])
 x0=harmonize_one(eq,G['SBP'][pos])
 rec={'qtd':q,'variant':variant,'rsid':rsid,'tissue':tissue,'pos38':pos,'pos37':pos+OFFSET,
      'ref':eq['ref'],'alt':eq['alt'],'beta_e':x0['beta_e'],'se_e':x0['se_e'],'p_e':x0['p_e'],
      'F':(x0['beta_e']/x0['se_e'])**2,'altfreq_eqtl':x0['altfreq_eqtl'],'altfreq_gwas':x0['altfreq_gwas']}
 for t in G:
  s=harmonize_one(eq,G[t][pos])
  bg,sg=s['beta_g'],s['se_g']; w=bg/s['beta_e']; sw=math.sqrt((sg/s['beta_e'])**2+(bg*s['se_e']/s['beta_e']**2)**2)
  rec[t]={'beta_g_alt':bg,'se_g':sg,'p_g':s['p_g'],'wald':w,'wald_se':sw,'z':w/sw,'p_wald':2*norm.sf(abs(w/sw))}
 rows.append(rec)
# LD among selected variants from GTEx v8 API
base='https://gtexportal.org/api/v2'; ld={}; vids=[x['variant']+'_b38' for x in rows]
for a in vids:
 pairs=[]; page=0
 while True:
  j=requests.get(base+'/dataset/ldByVariant',params={'variantId':a,'datasetId':'gtex_v8','page':page,'itemsPerPage':250},timeout=30).json(); pairs+=j['data']
  if page+1>=j.get('paging_info',{}).get('numberOfPages',1): break
  page+=1
 for b in vids:
  vals=[v for p,v in pairs if a in p and b in p]
  if vals: ld[f'{a}|{b}']=max(vals)
out={'instruments':rows,'ld_r2':ld,'IVW_lowLD':{}}
for t in G:
 sub=[r for r in rows if r['rsid'] in ['rs1544502','rs2283275']]
 w=np.array([1/r[t]['wald_se']**2 for r in sub]); est=np.array([r[t]['wald'] for r in sub])
 mu=float((w*est).sum()/w.sum()); se=math.sqrt(1/w.sum()); q=float((w*(est-mu)**2).sum())
 out['IVW_lowLD'][t]={'n_instruments':len(sub),'beta_mmHg_per_normalized_expression':mu,'se':se,
   'z':mu/se,'p':2*norm.sf(abs(mu/se)),'Cochran_Q':q,'Q_df':len(sub)-1,'Q_p':chi2.sf(q,len(sub)-1)}
 print('\n',t,'IVW',out['IVW_lowLD'][t])
 for r in sub: print(' ',r['rsid'],'eQTLbeta',round(r['beta_e'],3),'F',round(r['F'],1),'Wald',round(r[t]['wald'],3),'SE',round(r[t]['wald_se'],3),'P',round(r[t]['p_wald'],4))
print('\nLD',json.dumps(ld,indent=1))
json.dump(out,open('/app/analysis/mr_eqtl.json','w'),indent=2,default=float)

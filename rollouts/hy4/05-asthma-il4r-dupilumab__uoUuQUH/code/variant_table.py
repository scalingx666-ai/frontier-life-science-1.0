import pandas as pd, numpy as np, json
from locus_analysis import load_gwas
from r8_coloc import eqtls, gwas, load_r8
from susie_finemap import pos,ref,alt,key,idx_of,R,maf
T='/app/analysis/tables/'
sus=json.load(open(T+'susie_gwas.json'))
def get(d, p, ea, oa, col):
    x=d[(d.pos==p)&(d.EA==ea)&(d.OA==oa)]
    if len(x): return float(x.iloc[0][col])
    x=d[(d.pos==p)&(d.EA==oa)&(d.OA==ea)]
    if len(x): return -float(x.iloc[0][col]) if col in ('b','z') else float(x.iloc[0][col])
    return np.nan
sel=[(27315893,'G','T','blood_eQTL_lead rs8060025'),
     (27320573,'G','A','blood_eQTL rs6498011'),
     (27327706,'C','T','CD4_eQTL_lead rs35004258'),
     (27332642,'C','T','GWAS_GBMI_lead rs4787951'),
     (27347567,'G','A','GWAS_SuSiE_top rs?'),
     (27358181,'G','A','GWAS_SuSiE_L2'),
     (27347740,'T','A','lung_eQTL_lead rs2239346'),
     (27347740,'A','T','lung_eQTL_lead_rev')]
anchors=[27315893,27327706,27332642,27347567,27347740,27358181]
def ldrow(p,r,a):
    k=f'{p}_{r}_{a}'
    return [R[idx_of[k],idx_of[f'{q}_{rf}_{af}']]**2 if f'{q}_{rf}_{af}' in idx_of else np.nan for q,rf,af in []]
rows=[]
for p,ea,oa,label in sel:
    k=f'{p}_{ea}_{oa}'; kf=f'{p}_{oa}_{ea}'
    li=idx_of.get(k,idx_of.get(kf)); sign=1 if k in idx_of else -1
    rec=dict(pos=p,EA=ea,OA=oa,label=label,ldi=li,
             maf1000G=maf[li] if li is not None else np.nan,
             pip_GBMI=np.nan,pip_MVP=np.nan)
    for gn in ['asthma_GBMI','asthma_MVP']:
        v=sus[gn]; ks=v['key']
        if k in ks: rec['pip_'+gn.split('_')[1]]=v['pip'][ks.index(k)];rec['z_'+gn.split('_')[1]]=v['z'][ks.index(k)]
        elif kf in ks: rec['pip_'+gn.split('_')[1]]=v['pip'][ks.index(kf)];rec['z_'+gn.split('_')[1]]=-v['z'][ks.index(kf)]
    for n,d in eqtls.items(): rec['b_'+n.replace('eqtl_r8_','')]=get(d,p,ea,oa,'b'); rec['p_'+n.replace('eqtl_r8_','')]=get(d,p,ea,oa,'p')
    for n,d in gwas.items(): rec['b_'+n.replace('asthma_','')]=get(d,p,ea,oa,'b');rec['p_'+n.replace('asthma_','')]=get(d,p,ea,oa,'p')
    # LD r2 to anchor variants (use VCF alleles)
    for q in anchors:
        kk=[x for x in key if x.startswith(str(q)+'_')]
        j=idx_of[kk[0]] if kk else None
        rec['r2_'+str(q)]=float(R[li,j]**2) if (li is not None and j is not None) else np.nan
    rows.append(rec)
t=pd.DataFrame(rows)
t.to_csv(T+'selected_variants.tsv',sep='\t',index=False)
pd.set_option('display.width',400); pd.set_option('display.max_columns',60)
print(t[['pos','EA','OA','label','maf1000G','pip_GBMI','pip_MVP','z_GBMI','z_MVP']+[c for c in t if c.startswith('b_')]+[c for c in t if c.startswith('r2_')]].to_string(index=False,float_format=lambda x:f'{x:.3g}'))

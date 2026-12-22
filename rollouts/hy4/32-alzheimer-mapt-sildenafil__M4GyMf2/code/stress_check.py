import pandas as pd, numpy as np, gzip, requests, os
from scipy import stats
res=pd.read_csv('/app/analysis/tables/GSE254742_dose_trend.csv')
m=res[res.symbol=='MAPT'].iloc[0]
print('MAPT slope',m.slope_per10uM,'p',m.p,'q',m.q)
print('MAPT |slope| rank percentile (desc)',round((res.slope_per10uM.abs()>abs(m.slope_per10uM)).mean()*100,2),'% of genes larger')
print('MAPT t rank percentile',round((res.t.abs()>abs(m.t)).mean()*100,2),'% genes larger |t|')
print('n genes q<0.05 with |slope|>=MAPT',((res.q<0.05)&(res.slope_per10uM.abs()>=abs(m.slope_per10uM))).sum())
# GOA human (raw annotation)
f='/app/data/goa_human.gaf.gz'
if not os.path.exists(f):
    r=requests.get('https://ftp.ebi.ac.uk/pub/databases/GO/goa/HUMAN/goa_human.gaf.gz',timeout=120); open(f,'wb').write(r.content)
print('goa bytes',os.path.getsize(f))
go={}
with gzip.open(f,'rt') as fh:
    for l in fh:
        if l.startswith('!'): continue
        p=l.split('\t')
        if len(p)<15: continue
        if 'IDA' in p[6].split('|') or True: go.setdefault(p[4],set()).add(p[2])
print('GO terms',len(go))
terms={'GO:0034976':'response to endoplasmic reticulum stress','GO:0006986':'response to unfolded protein','GO:0045860':'positive regulation of protein kinase activity','GO:0005874':'microtubule','GO:0008017':'microtubule binding','GO:0048156':'tau protein binding','GO:0051726':'regulation of cell cycle'}
for g,name in terms.items():
    s=go.get(g,set())
    genes=s&set(res.symbol)
    top=set(res[res.q<0.05].symbol)
    if genes:
        k=len(top&genes); N=len(res); K=len(top); n=len(genes)
        p=stats.hypergeom.sf(k-1,N,K,n)
        print('GO',g,name,'n genes',n,'top dose-responsive overlap',k,'expected',round(K*n/N,2),'hypergeom p',p)

import pandas as pd, numpy as np, re
m=pd.read_csv('/app/analysis/kinome_kd_matrix.csv')
d=pd.read_csv('/app/data/aid1433.csv',skiprows=[1,2,3])
p=d[d.PUBCHEM_CID==5291].copy()
p['target']=p['Panel Name'].str.replace(' Inhibition Activity','',regex=False)
# classify mutants: parenthetical allele but not catalytic/pseudokinase domain annotations
mut=m.target.str.contains(r'\(',regex=True) & ~m.target.str.contains('Kin.Dom',regex=True)
print('panel constructs',len(m),'allelic-mutant constructs',mut.sum(),'wild-type/domain constructs',(~mut).sum())
print('BCR-ABL-like panel labels in PDF:',m[m.target.str.contains('BCR|BCR-ABL|Bcr-Abl',case=False,regex=True)].target.tolist())
print('BCR-ABL-like panel labels in PubChem:',p[p['Panel Name'].str.contains('BCR|BCR-ABL|Bcr-Abl',case=False,regex=True)]['Panel Name'].tolist())
x=m.Imatinib.fillna(10001)
for label,mask,den in [('all constructs',pd.Series(True,index=m.index),len(m)),('wild-type/domain constructs',~mut,(~mut).sum())]:
 print(label,'denominator',den)
 for th in [100,1000,3000]:
  n=((x<=th)&mask).sum(); print(f'  <= {th} nM: {n}/{den} = {n/den:.4f}')
print('cross-check PubChem AID 1433: imatinib Kd rows',len(p),'active <=3 uM',(p.Kd<=3).sum(),'min Kd uM',p.Kd.min())
print('top 20 PubChem panel values (uM):'); print(p.sort_values('Kd')[['Panel Name','Kd']].head(20).to_string(index=False))
# potency ratios vs wild-type ABL1
wt=float(m.loc[m.target=='ABL1','Imatinib'].iloc[0])
print('ABL1 wild-type Kd nM',wt)
for t in ['DDR1','ABL2','PDGFRB','KIT','DDR2','CSF1R','LCK']:
 v=float(m.loc[m.target==t,'Imatinib'].iloc[0]); print(t,v,'ratio Kd(target)/Kd(ABL1)',v/wt,'ratio Kd(ABL1)/Kd(target)',wt/v)
# rank of ABL1 among nonblank values
s=m.Imatinib.dropna().sort_values()
print('ABL1 rank by Kd among',len(s),'measured values:',list(s.index).index(m[m.target=='ABL1'].index[0])+1,'unique value rank',s.values.tolist().index(wt)+1)

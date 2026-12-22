import pandas as pd, numpy as np
root='/app/analysis/data/'
d1=pd.read_csv(root+'AID1346950.csv',skiprows=[1,2,3])
d2=pd.read_csv(root+'AID1346965.csv',skiprows=[1,2,3])
a=float(d1[d1.PUBCHEM_CID==9887712].pIC50_min.iloc[0]);b=float(d2[d2.PUBCHEM_CID==9887712].pIC50_min.iloc[0])
print('AID1346950 SGLT1 pIC50',a,'AID1346965 SGLT2 pIC50',b,'delta',round(b-a,4))
print('IC50 nM SGLT2',round(10**(9-b),4),'SGLT1',round(10**(9-a),4),'fold',round(10**(b-a),2))
m=pd.merge(d1[['PUBCHEM_CID','pIC50_min']].dropna(),d2[['PUBCHEM_CID','pIC50_min']].dropna(),on='PUBCHEM_CID',suffixes=('_1','_2'))
m['fold']=10**(m.pIC50_min_2-m.pIC50_min_1)
print('shared pIC50 ligands',len(m),'fold range',round(m.fold.min(),1),round(m.fold.max(),1));print(m.sort_values('fold',ascending=False).to_string(index=False))

import pandas as pd,numpy as np,re
from scipy.optimize import curve_fit
for aid,assay,label in [('1645849','HiBit','IFNb/MHC-I HiBit inhibition'),('1645850','CTG','CTG viability counterscreen')]:
    df=pd.read_csv(f'raw/AID{aid}.csv',skiprows=range(1,6))
    df=df[pd.to_numeric(df.PUBCHEM_CID,errors='coerce').notna()]
    conc=[0.0007768389,0.00233,0.00699,0.021,0.063,0.189,0.566,1.699,5.097,15.29,45.87]
    d=df[df.PUBCHEM_CID==134821691].iloc[0]
    print('\n===',label,'AID',aid,'rows',len(df),'===')
    print('depositor outcome',d.PUBCHEM_ACTIVITY_OUTCOME,'SMILES',d.PUBCHEM_EXT_DATASOURCE_SMILES)
    fits=[]
    for rep in [1,2,3]:
        y=np.array([float(d[f'{assay}-Activity at {c} uM-Replicate_{rep}']) for c in conc])
        def hill(c,top,bot,ac50,h): return bot+(top-bot)/(1+(c/ac50)**h)
        try:
            po,_=curve_fit(hill,conc,y,p0=[0,-90,0.1,1.0],bounds=([-50,-200,1e-5,0.2],[50,0,200,5]),maxfev=20000)
            pred=hill(np.array(conc),*po); r2=1-((y-pred)**2).sum()/((y-y.mean())**2).sum()
            fits.append((po[2],po[1],po[3],r2))
            print(f' rep{rep}: own 4-param Hill AC50={po[2]:.4g} uM, bottom={po[1]:.1f}%, slope={po[3]:.2f}, R2={r2:.3f}; raw range {y.min():.1f}..{y.max():.1f}%; depositor AC50={d[f"Potency-Replicate_{rep}"]} uM')
        except Exception as e: print(' fit error',e)
    print('summary own AC50 (uM) mean',np.mean([f[0] for f in fits]),'range',min(f[0] for f in fits),max(f[0] for f in fits))
    # potency ranking among all 48 compounds using depositor potencies, replicate 1
    q=df[['PUBCHEM_CID','PUBCHEM_EXT_DATASOURCE_SMILES','Potency-Replicate_1','Efficacy-Replicate_1','Phenotype-Replicate_1']].copy()
    q['Potency-Replicate_1']=pd.to_numeric(q['Potency-Replicate_1'],errors='coerce')
    print('compounds with numeric potency',q['Potency-Replicate_1'].notna().sum(),'median AC50',q['Potency-Replicate_1'].median(),'min',q['Potency-Replicate_1'].min(),'max',q['Potency-Replicate_1'].max())
    q=q.sort_values('Potency-Replicate_1');q['rank']=range(1,len(q)+1)
    print('deucravacitinib rank:',q[q.PUBCHEM_CID==134821691][['rank','Potency-Replicate_1','Efficacy-Replicate_1','Phenotype-Replicate_1']].to_string(index=False))
    print('most potent 5:');print(q.head(5)[['rank','Potency-Replicate_1','Efficacy-Replicate_1','PUBCHEM_CID']].to_string(index=False))
    q.to_csv(f'tables/AID{aid}_potency_ranking.tsv',sep='\t',index=False)

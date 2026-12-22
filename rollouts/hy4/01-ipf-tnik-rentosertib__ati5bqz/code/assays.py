"""Own analysis of PubChem BioAssay tabulated measurements for CID 164938183 and its congeneric series."""
import glob, os, math
import numpy as np, pandas as pd
from scipy import stats
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

D='/app/data'; T='/app/analysis/tables'
CID=164938183
def load(aid):
    rows=[]
    with open(f'{D}/aid_{aid}_records.csv') as f: lines=f.readlines()
    hdr=[x.strip() for x in lines[0].strip().split(',')]
    for line in lines[1:]:
        p=line.strip().split(',')
        if not p[0].isdigit(): continue
        rows.append(dict(zip(hdr,p)))
    df=pd.DataFrame(rows)
    for c in ['PubChem Standard Value','Standard Value']:
        if c in df: df[c]=pd.to_numeric(df[c],errors='coerce')
    return df

aids={a:load(a) for a in [1919108,2256483,2256486,2256487,2256488,2256530,2256538,2256539,2256540,2256550,2256551,2256552]}
smi='CC(C)N1C=NC(=C1C2=NC=C(N2)C(=O)NC3=CC=C(C=C3)N4CCN(CC4)C)C5=CC=C(C=C5)F'
print('=== raw measured values for rentosertib (CID 164938183)')
for a,df in aids.items():
    hit=df[df.PUBCHEM_CID.astype(str)==str(CID)]
    for _,r in hit.iterrows():
        print(f'  AID {a}: outcome={r["PUBCHEM_ACTIVITY_OUTCOME"]:11s} type={r.get("Standard Type",""):5s} rel={r.get("Standard Relation",""):2s} value={r.get("PubChem Standard Value")} uM (raw {r.get("Standard Value")} {r.get("Standard Units","")})')

ic1=float(aids[2256538][aids[2256538].PUBCHEM_CID.astype(str)==str(CID)]['PubChem Standard Value'].iloc[0])
ic2=float(aids[2256539][aids[2256539].PUBCHEM_CID.astype(str)==str(CID)]['PubChem Standard Value'].iloc[0])
kd=float(aids[2256540][aids[2256540].PUBCHEM_CID.astype(str)==str(CID)]['PubChem Standard Value'].iloc[0])
atp1,atp2=64.,2000.
R=ic2/ic1
Km=(atp2-R*atp1)/(R-1)
Ki1=ic1/(1+atp1/Km); Ki2=ic2/(1+atp2/Km)
print('\n=== ATP-competition analysis (Cheng-Prusoff, our own fit to the two IC50s)')
print(f'  IC50 at {atp1:.0f} uM ATP = {ic1*1000:.1f} nM; IC50 at {atp2/1000:.0f} mM ATP = {ic2*1000:.1f} nM')
print(f'  [ATP] fold increase = {atp2/atp1:.2f}x; IC50 fold shift = {R:.2f}x')
print(f'  competitive model IC50=Ki(1+[ATP]/Km): implied Km,ATP={Km:.2f} uM; Ki from low ATP={Ki1*1000:.2f} nM, Ki from high ATP={Ki2*1000:.2f} nM')
print(f'  noncompetitive model predicts IC50 ratio 1.0; uncompetitive predicts ratio <1; observed {R:.2f}')
print(f'  SPR Kd = {kd*1000:.1f} nM; Ki/Kd = {Ki1/kd:.2f} (independent-method agreement)')
# predicted IC50 at 70 uM ATP (patent radiometric assay) for comparison
print(f'  predicted IC50 at 70 uM ATP = {Ki1*(1+70/Km)*1000:.1f} nM; patent radiometric assay observed 66 nM (different format)')

print('\n=== selectivity / off-target data for rentosertib (censored values shown as >)')
sel={2256531:'Aurora B',2256532:'ErbB4',2256533:'PDGFRa',2256534:'KIT',2256535:'EGFR',2256536:'YES',2256537:'ALK4',2256511:'LCK',2256512:'VEGFR2',2256513:'CHRM1',1919109:'MAP4K4 (patent radiometric)'}
import json
d=json.load(open(f'{D}/pubchem_assaysummary.json')); cols=d['Table']['Columns']['Column']
recs=pd.DataFrame([dict(zip(cols,r['Cell'])) for r in d['Table']['Row']])
recs['val']=pd.to_numeric(recs['Activity Value [uM]'],errors='coerce')
for a,n in sel.items():
    r=recs[recs.AID==str(a)]
    for _,x in r.iterrows():
        print(f'  AID {a} {n:28s} outcome={x["Activity Outcome"]:11s} value={x["val"]} uM  name={x["Assay Name"][:80]}')

print('\n=== congeneric-series SAR (AID 2256483, enzymatic TNIK IC50 + SMILES)')
enz=aids[2256483].copy()
enz=enz[enz['PubChem Standard Value'].notna()&(enz['PubChem Standard Value']>0)]
enz['pIC50']=-np.log10(enz['PubChem Standard Value']*1e-6)
gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
ref=gen.GetFingerprint(Chem.MolFromSmiles(smi))
def sim(s):
    try: return DataStructs.TanimotoSimilarity(ref,gen.GetFingerprint(Chem.MolFromSmiles(s)))
    except: return np.nan
enz['sim']=enz['PUBCHEM_EXT_DATASOURCE_SMILES'].map(sim)
enz=enz.dropna(subset=['sim'])
rho,p=stats.spearmanr(enz['sim'],enz['pIC50'])
print(f'  n={len(enz)} analogs; Tanimoto(Morgan2) similarity to rentosertib range {enz.sim.min():.2f}-{enz.sim.max():.2f}')
print(f'  Spearman rho(similarity, pIC50)={rho:.3f}, p={p:.3g}; pIC50 range {enz.pIC50.min():.2f}-{enz.pIC50.max():.2f}')
print(f'  rentosertib pIC50 = {-math.log10(float(enz[enz.PUBCHEM_CID.astype(str)==str(CID)]["PubChem Standard Value"].iloc[0])*1e-6):.2f}')
# nearest neighbours
enz['dsim']=(enz.sim-1).abs()
print('  5 closest analogs (similarity, IC50 uM):',[(round(s,3),v) for s,v in enz.nsmallest(6,'dsim')[['sim','PubChem Standard Value']].values.tolist() if s<0.9999])

# Cross-assay pharmacology correlation: enzyme potency vs cell antifibrotic potency
print('\n=== enzyme vs cell-based antifibrotic potency across shared compounds')
for cell,name in [(2256486,'LX-2 COL1'),(2256487,'LX-2 alpha-SMA'),(2256550,'MRC5 alpha-SMA')]:
    c=aids[cell][['PUBCHEM_SID','PubChem Standard Value']].rename(columns={'PubChem Standard Value':'cell'})
    e=aids[2256483][['PUBCHEM_SID','PubChem Standard Value']].rename(columns={'PubChem Standard Value':'enz'})
    m=c.merge(e,on='PUBCHEM_SID'); m=m[(m.enz>0)&(m.cell>0)]
    if len(m)>3:
        r,p=stats.spearmanr(-np.log10(m.enz),-np.log10(m.cell))
        print(f'  {name}: n={len(m)} shared compounds, Spearman rho(pIC50_enzyme,pIC50_cell)={r:.3f}, p={p:.3g}')
        # exact permutation p
        y=-np.log10(m.cell.values).argsort().argsort(); x=-np.log10(m.enz.values)
        rr=[]
        perm=np.random.default_rng(0)
        for _ in range(5000): rr.append(stats.spearmanr(x,perm.permutation(y)).statistic)
        print(f'    permutation p(one-sided, rho>=obs) = {(np.array(rr)>=r).mean():.4g}')
    print('  ',m.head(3).to_dict('records'))

print('\n=== cellular selectivity window (antifibrotic IC50 vs cytotoxicity)')
vals={k:float(aids[k][aids[k].PUBCHEM_CID.astype(str)==str(CID)]['PubChem Standard Value'].iloc[0]) for k in [2256486,2256487,2256488,2256550,2256551,2256552,2256538,2256540]}
for k,v in vals.items(): print(f'  AID {k}: {v*1000:.1f} nM')
print(f'  LX-2: COL1 IC50 {vals[2256486]*1000:.0f} nM, aSMA IC50 {vals[2256487]*1000:.0f} nM, viability IC50 {vals[2256488]*1000:.0f} nM => window {vals[2256488]/vals[2256486]:.0f}x / {vals[2256488]/vals[2256487]:.0f}x')
print(f'  MRC5 (IPF donor): aSMA IC50 {vals[2256550]*1000:.0f} nM, viability IC50 {vals[2256551]*1000:.0f} nM => window {vals[2256551]/vals[2256550]:.2f}x')

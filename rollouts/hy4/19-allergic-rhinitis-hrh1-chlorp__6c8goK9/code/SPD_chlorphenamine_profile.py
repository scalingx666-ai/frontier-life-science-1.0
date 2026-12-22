import pandas as pd,numpy as np
f='data/SPD_MOESM4.xlsx'
D2=pd.read_excel(f,sheet_name='S Data 2',header=2)
D1=pd.read_excel(f,sheet_name='S Data 1',header=2)
D3=pd.read_excel(f,sheet_name='S Data 3',header=2)
key='SOYKEARSMXGVTM-UHFFFAOYSA-N'
r=D2[D2['drugcentral inchikey']==key].iloc[0]
print('identity',r['drugcentral name'],'id',r['drugcentral struct id'],'MW',r['rdkit:MolWt'])
print('Cmax tot uM',r['Cmax tot (uM)'],'PPB %',r['PPB %'],'Cmax free uM',r['Cmax, free (uM)'],'sources',r['Cmax source'],r['PPB source'],'qualifier',r['PPB qualifier'])
print('own free fraction reconstruction',1-r['PPB %']/100,'own free Cmax',r['Cmax tot (uM)']*(1-r['PPB %']/100))
Cmax=r['Cmax tot (uM)']; Cfree=r['Cmax, free (uM)']
S=D1[D1.inchi_key==key].copy()
print('\nSPD assay rows',len(S),'unique assay_group_name',S.assay_group_name.nunique())
act=S[(S['summarized prefix']=='=')&(S['summarized IC50']<=10)].sort_values('summarized IC50')
print('active (<=10 uM, "=")',len(act))
cols=['assay_id','assay_group_name','summarized prefix','summarized IC50','N CRC summarized','combined_Cmax_uM','combined_free_Cmax_uM','is_moa_drugcentral']
print(act[cols].head(20).to_string(index=False))
print('\nrank of HRH1 antagonist among "=" active results',1+int((act['summarized IC50']<act.loc[act.assay_group_name=='HRH1 antagonist','summarized IC50'].iloc[0]).sum()),'of',len(act))
print('assays with free Cmax >= IC50 (exposure/potency>=1)')
print(act.assign(ratio=Cfree/act['summarized IC50']).query('ratio>=1')[['assay_group_name','summarized IC50','ratio']].to_string(index=False))
print('\nspecific rows')
for g in ['HRH1 antagonist','HRH1 agonist','HRH2 Binding','HRH1 Binding','KCNH2 (dofelitide binding) inhibition']:
 s=S[S.assay_group_name==g]
 if len(s): print(g,s[['summarized prefix','summarized IC50','N CRC summarized','cmax_margin','free_cmax_margin']].to_string(index=False))
print('\nS Data 3 assay description for HRH1 antagonist group')
print(D3[D3['assay name'].astype(str).str.contains('HRH1',na=False)].to_string(index=False,max_colwidth=40))
# exposure-potency and simple occupancy calculations from raw assay values
vals={'PubChem AID1961765 antagonist AC50':0.056,'PubChem AID1961766 binding AC50':0.033,'PubChem AID351895 displacement IC50':0.066,'PubChem AID591511 Ki':0.007,'PubChem AID1063784 Ki low':0.00092,'PubChem AID1063784 Ki high':0.004467,'IUPHAR pKi 8.1-derived Ki':10**(-8.1)*1e6}
print('\nexposure/potency ratios')
for k,v in vals.items():
 print(k,'uM',v,'Cmax_tot/AC50',round(Cmax/v,3),'Cmax_free/AC50',round(Cfree/v,3),'Langmuir occupancy at free Cmax',round(Cfree/(Cfree+v),3))

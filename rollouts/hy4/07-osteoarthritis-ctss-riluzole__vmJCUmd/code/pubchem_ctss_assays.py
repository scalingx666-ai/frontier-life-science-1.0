import json,pandas as pd,numpy as np
D=pd.read_csv('/app/analysis/riluzole_assaysummary.csv',dtype=str).fillna('')
j=json.load(open('/app/data/aid501_sid855844.json'))['PC_AssaySubmit']
descr=j['assay']['descr']; data=j['data'][0]
t={x['tid']:list(x['value'].values())[0] for x in data['data']}
print('AID',descr['aid']['id'],'name',descr['name'],'target',descr['target'],'SID',data['sid'],'outcome code',data['outcome'])
print('activity columns',[(x['tid'],x['name']) for x in descr['results']])
print('assay rows in riluzole CID summary',len(D),'distinct AIDs',D.AID.nunique(),'distinct SIDs',D.SID.nunique(),'rows with numeric activity',D['Activity Value [uM]'].ne('').sum())
mask=(D['Target GeneID']=='1520')|(D['Target Accession'].str.contains('NP_004070|P25774',case=False,regex=True))|(D['Assay Name'].str.contains('cathepsin S|CTSS',case=False,regex=True))
C=D[mask]
print('human CTSS / cathepsin-S rows\n',C.to_string(index=False))
print('CTSS rows with numeric activity',C['Activity Value [uM]'].ne('').sum(),'AIDs',C.AID.unique().tolist())
for plate in [1,2]:
    sig=t[3 if plate==1 else 14]; con=t[4 if plate==1 else 15]; blank=t[8 if plate==1 else 19]
    inh=100*(1-(sig-blank)/(con-blank)); zf=t[13 if plate==1 else 24]; sb=t[12 if plate==1 else 23]
    print(f'plate {plate}: raw FU signal {sig}, control mean {con}, blank mean {blank}, recalculated %inhibition {inh:.3f}, reported tid{plate} {t[plate]}, Z-factor {zf}, S/B {sb}')
print('cross-check reported percent inhibition',t[1],t[2])
print('controls wells',t[6],t[10],t[17],t[21],'CV% control/blank',t[7],t[11],t[18],t[22])
print('assay comment summary lines of interest')
for line in descr['comment']:
    if any(x in line for x in ['>30%','> 30','61996','33 compounds','Activity Outcome']): print(' ',line)

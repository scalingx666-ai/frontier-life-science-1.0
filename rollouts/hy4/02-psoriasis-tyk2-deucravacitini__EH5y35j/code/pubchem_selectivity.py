import json,requests,csv,io,math
s=json.load(open('/app/analysis/pubchem_assaysummary_CID134821691.json'))['Table']
cols=s['Columns']['Column']; rows=[dict(zip(cols,r['Cell'])) for r in s['Row']]
byaid={}
for r in rows:
 if r['CID']=='134821691': byaid.setdefault(r['AID'],[]).append(r)
aids='''1579111 1579112 1579113 1579114 1579115 1579116 1579117 1579023 1579024 1579030 1579031 1579032 1579033 1579034 1579035 1579036 1579037 1579038 1579046 1579028 1579053 1579054 1579055 1579056 1579057 1634169 1744127 1975428 1975474 1975475 1975476 1975477 1975484 2011234 2011246 2011264 2011265 2041393 2056792 2056793 2056794 2056795 2056796'''.split()
out=[]
for aid in aids:
 u=f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/CSV'
 txt=requests.get(u,timeout=60).text
 cr=csv.DictReader(io.StringIO(txt))
 rec=None
 for row in cr:
  if row.get('PUBCHEM_CID')=='134821691' and (row.get('PUBCHEM_RESULT_TAG') or '').isdigit(): rec=row; break
 meta=byaid.get(aid,[{}])[0]
 if rec is None: print('NO_CSV_RESULT',aid); continue
 val=float(rec.get('PubChem Standard Value') or 'nan')
 out.append({'AID':aid,'name':meta.get('Assay Name',''),'type':rec.get('Standard Type',''),'relation':rec.get('Standard Relation',''),'uM':val,'nM':val*1000,'raw_value':rec.get('Standard Value',''),'raw_units':rec.get('Standard Units',''),'outcome':rec.get('PUBCHEM_ACTIVITY_OUTCOME',''),'target':meta.get('Target Accession',''),'PMID':meta.get('PubMed ID','')})
with open('/app/analysis/pubchem_selectivity_raw.tsv','w') as f:
 w=csv.DictWriter(f,fieldnames=list(out[0]),delimiter='\t'); w.writeheader(); w.writerows(out)
for r in out: print(r['AID'],r['relation'],r['uM'],r['type'],r['outcome'],r['name'][:120])
def get(aid): return next(r for r in out if r['AID']==aid)
t=get('1579115')['uM']; ki=get('1579116')['uM']; kd=get('2011264')['uM']; cell=get('1579030')['uM']; wb=get('1579024')['uM']
print('\nBIOCHEMICAL RATIOS vs TYK2 JH2 IC50 %.6g uM'%t)
for aid in ['1579111','1579112','1579113','1579114','1579117','2011265','2011234','1975474','1975475','1975476','1975477']:
 r=get(aid); print(aid,r['relation'],r['uM'],'ratio',r['uM']/t,r['name'][:90])
print('\nCELLULAR RATIOS vs TYK2 pSTAT5 %.6g uM'%cell)
for aid in ['1579031','1579033','1579034','1579035','1579032','1579036','1579038','1579046']:
 r=get(aid); print(aid,r['relation'],r['uM'],'ratio',r['uM']/cell,r['name'][:90])
print('\nWHOLE BLOOD ratio JAK1/3 IL2 vs TYK2 IFNa',get('1579037')['uM']/wb)
print('Kd ratios JAK1/TYK2,JAK2/TYK2',get('2011265')['uM']/kd,get('2011234')['uM']/kd)

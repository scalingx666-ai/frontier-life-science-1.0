import json,numpy as np
D='/app/data/'
holo=json.load(open(D+'structure_sym3.json')); bfac=json.load(open(D+'bfactor3.json')); val=json.load(open(D+'validation_rscc3.json'))
first=json.load(open(D+'structure_holo.json'))
cl=json.load(open(D+'clinvar_analysis.json'));age=json.load(open(D+'age_analysis.json'))
fib=json.load(open(D+'fibril_meta2.json'));geom=json.load(open(D+'fibril_geom2.json'));cmp=json.load(open(D+'fibril_native_compare.json'))
pro=json.load(open(D+'proteomics_summary.json'));geo=json.load(open(D+'geo_perturbation.json'));el=json.load(open(D+'elastic_perturbation.json'))
print('=== FINAL NUMBERS ===')
ligs=[l for v in holo.values() for l in v['ligands']]
print('holo PDB entries',len(holo),'ligand instances (symmetry-expanded)',len(ligs),
      'contacts per ligand min/median/max',min(l['contacts'] for l in ligs),np.median([l['contacts'] for l in ligs]),max(l['contacts'] for l in ligs),
      'instances bridging >=2 chain/image groups',sum(l['nbridging']>=2 for l in ligs))
print('consensus pocket residues',bfac['pocket'])
print('holo monomer RMSD to 1DVQ',round(min(v['rmsd'][0] for v in first['holo'].values()),2),'-',round(max(v['rmsd'][0] for v in first['holo'].values()),2),'A')
print('validation entries',len(val),'ligand RSCC instances',sum(len(v['lig_rscc']) for v in val),'mean',round(np.mean([x for v in val for x in v['lig_rscc']]),4),'min',min(x for v in val for x in v['lig_rscc']))
print('B-factor apo/holo n',len(bfac['apo']),len(bfac['holo']),'median pocket/rest ratios',round(np.median([x['ratio'] for x in bfac['apo']]),3),round(np.median([x['ratio'] for x in bfac['holo']]),3))
print('ClinVar TTR records 504; P/LP missense',len(cl['plp']),'unique mature positions',len(set(v['mature'] for v in cl['plp'])),'benign',len(cl['ben']),'VUS/conflicting',len(cl['vus']))
print('buried OR/p: P/LP',sum(v['mature'] in set(cl['buried']) for v in cl['plp']),'/',len(cl['plp']),'ctrl',sum(v['mature'] in set(cl['buried']) for v in cl['ben']+cl['vus']),'/',len(cl['ben']+cl['vus']))
print('age OR/year',age['logit_or_per_year'],'p',age['logit_p'],'perm p',age['permutation_p'])
heart=[p for p,d in fib.items() if (d['tissue'] and d['tissue'].lower() in ('heart','cardiac')) or (d['organ'] and d['organ'].lower()=='heart')]
print('fibril deposits',len(fib),'explicit heart provenance',len(heart),'sequence variants',[(p,d['variants']) for p,d in fib.items() if d['variants']])
print('beta fraction mean/range',round(np.mean([d['beta_fraction'] for d in geom.values()]),3),round(min(d['beta_fraction'] for d in geom.values()),3),round(max(d['beta_fraction'] for d in geom.values()),3),'rise mean',round(np.mean([d['rise'] for d in fib.values()]),3))
print('native contacts retained range',min(r['retained'] for r in cmp),max(r['retained'] for r in cmp),'/',cmp[0]['native_contacts'],'RMSD range',round(min(r['rmsd'] for r in cmp),1),round(max(r['rmsd'] for r in cmp),1))
print('proteomics biopsies',len(pro),'TTR detected',sum(r['ttr_present'] for r in pro),'TTR-dominant',sum(r['ttr_fraction']>=0.10 for r in pro),'APCS detected',sum(r['apcs_present'] for r in pro))
print('GEO FDR significant contrasts',sum(v['n_fdr'] for v in geo['GSE294021'].values()),'GSE175917',geo['GSE175917'],'permutation null median',np.median(geo['permutation_null']))
print('elastic ligand k=1 compliance',el['dose']['1'],'apo',el['apo_compliance'],'decoy',el['decoy_compliance'])

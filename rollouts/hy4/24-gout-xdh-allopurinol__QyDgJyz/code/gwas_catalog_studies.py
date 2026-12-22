import requests, json, pathlib
b='https://www.ebi.ac.uk/gwas/rest/api/v2'
out={}
for eid in ['EFO_0004531','EFO_0004761','MONDO_0005393','EFO_0021525','EFO_0007935']:
 r=requests.get(b+'/studies',params={'efo_id':eid,'full_pvalue_set':True,'size':100,'show_child_trait':False},timeout=90)
 print('\n###',eid,r.status_code)
 if not r.ok: print(r.text[:200]); continue
 d=r.json(); print('total',d.get('page',{}).get('totalElements'))
 studies=d.get('_embedded',{}).get('studies',[])
 for x in studies:
  rec={k:x.get(k) for k in ['accession_id','disease_trait','initial_sample_size','snp_count','pubmed_id','full_summary_stats','discovery_ancestry','cohort']}
  print(json.dumps(rec))
 out[eid]=studies
pathlib.Path('/app/analysis/tables/gwas_studies.json').write_text(json.dumps(out,indent=2))

"""Distances of GWAS lead markers from the MYH7 ClinVar-defined core interval."""
from __future__ import annotations
import json
from common import DATA, PROOF, write_json

positions=[]
for line in (DATA/'clinvar_family_summaries.jsonl').open():
    record=json.loads(line)['record']
    if not any(g.get('symbol')=='MYH7' for g in record.get('genes',[])):continue
    for loc in record.get('variation_set',[{}])[0].get('variation_loc',[]):
        if loc.get('assembly_name')=='GRCh37' and loc.get('start','').isdigit():positions.append(int(loc['start']))
positions.sort();low=positions[int(.01*len(positions))];high=positions[int(.99*len(positions))]
results=json.loads((PROOF/'gwas_results.json').read_text())
for study,result in results.items():
    lead=result['lead']['base_pair_location']
    result['MYH7_core_GRCh37']=[low,high]
    result['lead_distance_to_MYH7_core_bp']=0 if low<=lead<=high else min(abs(low-lead),abs(high-lead))
    result['lead_inside_MYH7_core']=low<=lead<=high
    print(study,result['label'],'lead',lead,'core',[low,high],'distance',result['lead_distance_to_MYH7_core_bp'])
write_json('gwas_results.json',results)

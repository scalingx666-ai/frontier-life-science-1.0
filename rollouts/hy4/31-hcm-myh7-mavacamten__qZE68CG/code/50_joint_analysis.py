"""Joint controls: ClinVar domain architecture and the mavacamten binding pocket."""
from __future__ import annotations
import json, re
from collections import Counter
from scipy.stats import fisher_exact, hypergeom, binomtest
from common import DATA, PROOF, write_json

# UniProt sequence-feature coordinates (GFF), not literature conclusions.
features={'motor_domain':(85,778),'IQ_domain':(781,810),'coiled_coil_rod':(839,1935),
          'actin_binding_1':(655,677),'actin_binding_2':(757,771)}
for line in (DATA/'P12883.gff').read_text().splitlines():
    if line.startswith('#'):continue
    cols=line.split('\t')
    if len(cols)>8 and cols[2]=='Domain' and 'Myosin motor' in cols[8]:features['motor_domain']=(int(cols[3]),int(cols[4]))
    if len(cols)>8 and cols[2]=='Coiled coil':features['coiled_coil_rod']=(int(cols[3]),int(cols[4]))

records=[json.loads(line)['record'] for line in (DATA/'clinvar_family_summaries.jsonl').open()]
myh7_ids=set(json.loads((DATA/'clinvar_family_ids.json').read_text())['MYH7'])
HCM=re.compile(r'(hypertrophic.*cardiomyopathy|cardiomyopathy.*hypertrophic|\bHCM\b)',re.I)
def hcm(r):return any(HCM.search(t.get('trait_name','')) for t in r.get('germline_classification',{}).get('trait_set',[]))
def cls(r):return r.get('germline_classification',{}).get('description','').lower()
def pos(r):
    match=re.search(r'(\d+)',r.get('protein_change','') or '')
    return int(match.group(1)) if match else None
def miss(r):return 'missense variant' in (r.get('molecular_consequence_list') or [])
def positions(kind):
    allowed={'PLP':{'pathogenic','likely pathogenic','pathogenic/likely pathogenic'},
             'BLB':{'benign','likely benign','benign/likely benign'},
             'VUS':{'uncertain significance','uncertain risk allele'}}[kind]
    return {pos(r) for r in records if r['uid'] in myh7_ids and hcm(r) and cls(r) in allowed and miss(r) and pos(r)}
plp,blb,vus=positions('PLP'),positions('BLB'),positions('VUS')
struct=json.loads((PROOF/'structure_chemistry_results.json').read_text())['pocket_overlaps']
consensus=set(struct['consensus_XB2_positions']);union=set(struct['union_XB2_positions'])
length=1935

def overlap_test(pocket,observed):
    # Universe = MYH7 residues; 'successes' = pocket residues; draws = unique P/LP missense positions.
    p=float(hypergeom.sf(observed-1,length,len(pocket),len(plp)))
    return {'pocket_residues':len(pocket),'PLP_positions':len(plp),'observed_overlap':observed,
            'overlap':sorted(plp&pocket),'hypergeometric_p_ge_observed':p,
            'expected_overlap':len(pocket)*len(plp)/length}

low,high=features['motor_domain']
plp_motor={p for p in plp if low<=p<=high};blb_motor={p for p in blb if low<=p<=high}
motor_or,motor_p=fisher_exact([[len(plp_motor),len(plp)-len(plp_motor)],
                               [len(blb_motor),len(blb)-len(blb_motor)]])
motor_binomial=binomtest(len(plp_motor),len(plp),(high-low+1)/length,alternative='greater')
actin=set(range(features['actin_binding_1'][0],features['actin_binding_1'][1]+1))|set(range(features['actin_binding_2'][0],features['actin_binding_2'][1]+1))
result={
 'uniprot_features':features,
 'clinvar_unique_missense_positions':{'PLP_HCM':len(plp),'BLB_HCM':len(blb),'VUS_HCM':len(vus)},
 'domain_counts':{name:{'PLP_HCM':sum(a<=p<=b for p in plp),'BLB_HCM':sum(a<=p<=b for p in blb),
                        'VUS_HCM':sum(a<=p<=b for p in vus)} for name,(a,b) in features.items()},
 'motor_domain_tests':{'PLP_in_motor':len(plp_motor),'BLB_in_motor':len(blb_motor),
  'fisher_OR_vs_BLB':float(motor_or),'fisher_p':float(motor_p),
  'uniform_binomial_p':float(motor_binomial.pvalue),'expected_uniform_fraction':(high-low+1)/length},
 'drug_pocket_vs_variation':{'consensus':overlap_test(consensus,len(plp&consensus)),
                             'union':overlap_test(union,len(plp&union)),
                             'consensus_within_motor_domain':sum(low<=p<=high for p in consensus),
                             'consensus_in_actin_binding_regions':sorted(consensus&actin),
                             'BLB_in_consensus':sorted(blb&consensus),
                             'VUS_in_consensus':sorted(vus&consensus)},
 'interpretive_controls':{
   'ClinVar_assertions_are_not_case_control_counts':True,
   'curated_annotations_used_as_coordinate_sources_only':True,
   'structural_pocket_overlap_does_not_by_itself_establish_variant_rescue':True,
 }
}
write_json('joint_results.json',result)
print(json.dumps(result,indent=2))

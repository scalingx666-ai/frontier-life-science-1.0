"""Stream raw HCM GWAS summary statistics and test the MYH7 locus.

The locus window is derived from the coordinates of MYH7 ClinVar records
(GRCh37 1st-99th percentile plus 50 kb), not from a GWAS Catalog association.
No curated association or conclusion field is used.
"""
from __future__ import annotations
import gzip, json, math, sys
from pathlib import Path
from common import DATA, PROOF, write_json

STUDIES={"GCST90435255":"HCM, sarcomere-positive","GCST90435256":"HCM, sarcomere-negative"}
# GRCh37; from ClinVar MYH7 variant positions, 1st/99th percentile +/- 50 kb.
START,STOP=23832000,23954000
GWS=5e-8

def locus_coordinates():
    positions=[]
    with (DATA/'clinvar_family_summaries.jsonl').open() as handle:
        for line in handle:
            record=json.loads(line)['record']
            if not any(g.get('symbol')=='MYH7' for g in record.get('genes',[])):
                continue
            for loc in record.get('variation_set',[{}])[0].get('variation_loc',[]):
                if loc.get('assembly_name')=='GRCh37' and loc.get('start','').isdigit():
                    positions.append(int(loc['start']))
    positions.sort()
    low=positions[int(.01*len(positions))]; high=positions[int(.99*len(positions))]
    return low-50000, high+50000, positions[int(.5*len(positions))]

def process(study,label):
    path=DATA/f'{study}.tsv.gz'
    total=0; p_values_below={GWS:0}
    region=[]; n_region=0; lead=None; gws_leads=[]
    with gzip.open(path,'rt') as handle:
        header=handle.readline().rstrip('\n').split('\t')
        for line in handle:
            fields=line.rstrip('\n').split('\t')
            if len(fields)<8: continue
            row=dict(zip(header,fields))
            try: p=float(row['p_value'])
            except ValueError: continue
            total+=1
            if p<=GWS: p_values_below[GWS]+=1
            if row['chromosome']!='14': continue
            try: pos=int(row['base_pair_location'])
            except ValueError: continue
            if not START<=pos<=STOP: continue
            n_region+=1
            item={k:row.get(k,'') for k in ['base_pair_location','effect_allele','other_allele','beta','standard_error','effect_allele_frequency','p_value','rs_id','variant_id','n']}
            item['p_value']=p
            item['base_pair_location']=pos
            region.append(item)
            if lead is None or p<lead['p_value']: lead=item
            if p<=GWS: gws_leads.append(item)
    # Empirical rank of the locus lead p among all valid genome-wide p-values.
    count_as_small=0
    with gzip.open(path,'rt') as handle:
        header=handle.readline().rstrip('\n').split('\t')
        index=header.index('p_value'); chrom=header.index('chromosome')
        for line in handle:
            fields=line.rstrip('\n').split('\t')
            if len(fields)<=index: continue
            try: p=float(fields[index])
            except ValueError: continue
            if p<=lead['p_value']: count_as_small+=1
    region.sort(key=lambda r:r['p_value'])
    result={'study':study,'label':label,'file':str(path),'assembly':'GRCh37',
      'locus_window':[START,STOP],'valid_p_values':total,'region_variants':n_region,
      'genomewide_significant_variants':p_values_below[GWS],
      'region_genomewide_significant':len(gws_leads),
      'lead':lead,'lead_empirical_rank':count_as_small,
      'lead_empirical_quantile':count_as_small/total,
      'lead_bonferroni_p_region':min(1,lead['p_value']*n_region),
      'top_15_region':region[:15]}
    return result

if __name__=='__main__':
    low,high,median=locus_coordinates()
    print('ClinVar-derived locus',low,high,'median',median,file=sys.stderr)
    selected=sys.argv[1:] or list(STUDIES)
    results={s:process(s,STUDIES[s]) for s in selected}
    # Cross-study contrast at the positive-study lead marker, if both processed.
    if len(results)==2:
        lead=results['GCST90435255']['lead']
        marker=lead['variant_id']; allele=lead['effect_allele']; other=lead['other_allele']
        for study,result in results.items():
            match=None
            with gzip.open(DATA/f'{study}.tsv.gz','rt') as handle:
                header=handle.readline().rstrip('\n').split('\t')
                for line in handle:
                    fields=line.rstrip('\n').split('\t'); row=dict(zip(header,fields))
                    if row.get('variant_id')==marker or (row.get('chromosome')=='14' and row.get('base_pair_location')==str(lead['base_pair_location']) and row.get('effect_allele')==allele and row.get('other_allele')==other):
                        match={k:row.get(k,'') for k in ['base_pair_location','effect_allele','other_allele','beta','standard_error','effect_allele_frequency','p_value','rs_id','variant_id','n']};break
            result['matched_positive_lead']=match
    out=PROOF/'gwas_results.json'
    if out.exists():
        existing=json.loads(out.read_text()); existing.update(results)
    else: existing=results
    write_json('gwas_results.json',existing)
    print(json.dumps(existing,indent=2))

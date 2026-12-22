"""Own statistical analysis of raw ClinVar variant assertions.

No ClinVar 'gene-disease validity' conclusion is used: each record is reduced to
its submitted gene symbols, trait strings, germline significance, review status,
submitter accessions, molecular consequence and protein coordinate.
"""
from __future__ import annotations
import json, math, re
from collections import Counter, defaultdict
import numpy as np
from scipy.stats import fisher_exact, binomtest
from common import DATA, PROOF, write_json

records = []
with (DATA / "clinvar_family_summaries.jsonl").open() as handle:
    for line in handle:
        item = json.loads(line)
        item["record"]["uid"] = item["uid"]
        records.append(item["record"])
counts = json.loads((DATA / "clinvar_index_counts.json").read_text())
ids_by_gene = json.loads((DATA / "clinvar_family_ids.json").read_text())
gene_of_uid = {uid: [] for uid in {r["uid"] for r in records}}
for gene, uids in ids_by_gene.items():
    for uid in uids:
        if uid in gene_of_uid:
            gene_of_uid[uid].append(gene)

HCM = re.compile(r"(hypertrophic.*cardiomyopathy|cardiomyopathy.*hypertrophic|\bHCM\b)", re.I)
def traits(record):
    return [t.get("trait_name", "") for t in record.get("germline_classification", {}).get("trait_set", [])]
def hcm(record):
    return any(HCM.search(t) for t in traits(record))
def classification(record):
    return record.get("germline_classification", {}).get("description", "")
def is_plp(record):
    c = classification(record).lower()
    return c in {"pathogenic", "likely pathogenic", "pathogenic/likely pathogenic"}
def is_blb(record):
    c = classification(record).lower()
    return c in {"benign", "likely benign", "benign/likely benign"}
def is_vus(record):
    c = classification(record).lower()
    return c in {"uncertain significance", "uncertain risk allele"} or c.startswith("conflicting")
def high_review(record):
    s = record.get("germline_classification", {}).get("review_status", "").lower()
    return ("expert panel" in s or "practice guideline" in s or
            ("multiple submitters" in s and "no conflicts" in s))
def scv_count(record):
    return len(record.get("supporting_submissions", {}).get("scv", []))
def consequences(record):
    return record.get("molecular_consequence_list", []) or []
def protein_pos(record):
    m = re.search(r"(\d+)", record.get("protein_change", "") or "")
    return int(m.group(1)) if m else None
def grch38(record):
    for loc in record.get("variation_set", [{}])[0].get("variation_loc", []):
        if loc.get("assembly_name") == "GRCh38" and loc.get("status") == "current":
            return loc.get("start")
    return None

myh7 = [r for r in records if "MYH7" in gene_of_uid[r["uid"]]]
plp = [r for r in myh7 if is_plp(r)]
blb = [r for r in myh7 if is_blb(r)]
vus = [r for r in myh7 if is_vus(r)]
hcm_plp = [r for r in plp if hcm(r)]
hcm_blb = [r for r in blb if hcm(r)]
hcm_vus = [r for r in vus if hcm(r)]
other_plp = [r for r in plp if not hcm(r)]
high_hcm_plp = [r for r in hcm_plp if high_review(r)]

# Variant consequence and motor-domain tests, using 1..781 as the structurally
# observed motor-domain construct in PDB 8QYR (781 residues).
def is_missense(r): return "missense variant" in consequences(r)
motor_plp = [r for r in hcm_plp if is_missense(r) and protein_pos(r) and protein_pos(r) <= 781]
motor_blb = [r for r in hcm_blb if is_missense(r) and protein_pos(r) and protein_pos(r) <= 781]
all_miss_plp = [r for r in hcm_plp if is_missense(r) and protein_pos(r)]
all_miss_blb = [r for r in hcm_blb if is_missense(r) and protein_pos(r)]
miss_table = [[sum(is_missense(r) for r in hcm_plp), len(hcm_plp) - sum(is_missense(r) for r in hcm_plp)],
              [sum(is_missense(r) for r in hcm_blb), len(hcm_blb) - sum(is_missense(r) for r in hcm_blb)]]
motor_table = [[len(motor_plp), len(all_miss_plp) - len(motor_plp)],
               [len(motor_blb), len(all_miss_blb) - len(motor_blb)]]
miss_or, miss_p = fisher_exact(miss_table)
motor_or, motor_p = fisher_exact(motor_table)
uniform_test = binomtest(len(motor_plp), len(all_miss_plp), 781 / 1935, alternative="greater")

# Database-index enrichment: MYH7 gene records vs HCM-labelled records.
N = counts["all_records"]
a = counts["myh7_and_hcm"]
b = counts["myh7_gene"] - a
c = counts["hcm_phenotype"] - a
d = N - a - b - c
index_or, index_p = fisher_exact([[a, b], [c, d]])

# Sequence-family specificity: genes chosen only by MYH symbol pattern.
by_gene = {}
for gene in sorted(ids_by_gene):
    subset = [r for r in records if gene in gene_of_uid[r["uid"]]]
    g_plp = [r for r in subset if is_plp(r) and hcm(r)]
    by_gene[gene] = {"records": len(subset), "hcm_plp": len(g_plp),
                     "hcm_plp_high_review": sum(high_review(r) for r in g_plp)}
for gene, value in by_gene.items():
    if gene == "MYH7":
        continue
    table = [[by_gene["MYH7"]["hcm_plp"], by_gene["MYH7"]["records"] - by_gene["MYH7"]["hcm_plp"]],
             [value["hcm_plp"], value["records"] - value["hcm_plp"]]]
    odds, pval = map(float, fisher_exact(table))
    value["fisher_or_vs_MYH7"] = None if math.isinf(odds) else odds
    value["fisher_p_vs_MYH7"] = pval
controls = [v for k, v in by_gene.items() if k != "MYH7"]
pooled = {"records": sum(v["records"] for v in controls), "hcm_plp": sum(v["hcm_plp"] for v in controls)}
pooled_or, pooled_p = fisher_exact([[by_gene["MYH7"]["hcm_plp"], by_gene["MYH7"]["records"] - by_gene["MYH7"]["hcm_plp"]],
                                    [pooled["hcm_plp"], pooled["records"] - pooled["hcm_plp"]]])

results = {
  "records": {"family_unique": len(records), "MYH7": len(myh7), "MYH7_PLP": len(plp),
              "MYH7_BLB": len(blb), "MYH7_VUS_or_conflicting": len(vus)},
  "MYH7_trait_counts": {"PLP_HCM": len(hcm_plp), "PLP_nonHCM": len(other_plp),
                        "BLB_HCM": len(hcm_blb), "VUS_or_conflicting_HCM": len(hcm_vus),
                        "PLP_HCM_high_review": len(high_hcm_plp),
                        "PLP_HCM_multiple_SCV": sum(scv_count(r) >= 2 for r in hcm_plp),
                        "PLP_HCM_median_SCV": float(np.median([scv_count(r) for r in hcm_plp]))},
  "review_status_PLP_HCM": dict(Counter(r["germline_classification"]["review_status"] for r in hcm_plp).most_common()),
  "top_nonHCM_traits_in_PLP": dict(Counter(t for r in other_plp for t in traits(r)).most_common(12)),
  "top_HCM_traits_in_PLP": dict(Counter(t for r in hcm_plp for t in traits(r)).most_common(12)),
  "variant_consequences": {"PLP_HCM": dict(Counter(c for r in hcm_plp for c in consequences(r)).most_common(10)),
                           "BLB_HCM": dict(Counter(c for r in hcm_blb for c in consequences(r)).most_common(10))},
  "missense_enrichment": {"table_PLP_HCM_vs_BLB_HCM": miss_table, "odds_ratio": float(miss_or), "p_value": float(miss_p)},
  "motor_domain": {"boundary": [1, 781], "all_missense_PLP": len(all_miss_plp), "motor_missense_PLP": len(motor_plp),
                   "all_missense_BLB": len(all_miss_blb), "motor_missense_BLB": len(motor_blb),
                   "table": motor_table, "odds_ratio": float(motor_or), "p_value": float(motor_p),
                   "uniform_binomial_p": float(uniform_test.pvalue),
                   "unique_motor_positions_PLP": len({protein_pos(r) for r in motor_plp}),
                   "top_hotspots_PLP": dict(Counter(protein_pos(r) for r in all_miss_plp if protein_pos(r)).most_common(12))},
  "clinvar_index_enrichment": {"table": [[a, b], [c, d]], "odds_ratio": float(index_or), "p_value": float(index_p),
                                "raw_counts": {k: counts[k] for k in ["all_records", "myh7_gene", "hcm_phenotype", "myh7_and_hcm"]}},
  "family_controls": by_gene,
  "pooled_family_controls": {**pooled, "odds_ratio_vs_MYH7": float(pooled_or), "p_value_vs_MYH7": float(pooled_p)},
  "examples": {"PLP_HCM_high_review": [{"uid": r["uid"], "title": r["title"], "significance": classification(r),
      "review_status": r["germline_classification"]["review_status"], "traits": traits(r),
      "scv_count": scv_count(r), "protein_change": r.get("protein_change", ""), "GRCh38_start": grch38(r)}
      for r in high_hcm_plp[:10]]},
}
write_json("clinvar_results.json", results)
print(json.dumps(results, indent=2))

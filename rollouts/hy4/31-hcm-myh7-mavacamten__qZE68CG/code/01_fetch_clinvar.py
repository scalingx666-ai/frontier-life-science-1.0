"""Fetch raw ClinVar records for MYH7 and a sequence-family control panel.

The control panel is selected from UniProt's reviewed human entries by primary
gene symbol matching ^MYH[0-9]+B?$, not from a disease-gene list.
"""
from __future__ import annotations
import json, re, time
import pandas as pd
from common import DATA, PROOF, get, post, esearch_count, esearch_ids, esummaries, write_json

uniprot_url = "https://rest.uniprot.org/uniprotkb/stream"
params = {"query": "(gene:MYH*) AND (organism_id:9606) AND (reviewed:true)",
          "fields": "accession,id,gene_primary,protein_name,length", "format": "tsv"}
text = get(uniprot_url, params, timeout=60).text
(DATA / "human_MYH_uniprot.tsv").write_text(text)
genes = [g for g in pd.read_csv(DATA / "human_MYH_uniprot.tsv", sep="\t")["Gene Names (primary)"].astype(str)
         if re.fullmatch(r"MYH\d+B?", g)]
genes = sorted(set(genes), key=lambda g: (g != "MYH7", g))
print("family genes", len(genes), genes)

counts, ids_by_gene = {}, {}
terms = {
    "all_records": "all[filter]",
    "hcm_phenotype": '"hypertrophic cardiomyopathy"[DIS]',
    "myh7_gene": "MYH7[GENE]",
    "myh7_and_hcm": 'MYH7[GENE] AND "hypertrophic cardiomyopathy"[DIS]',
}
for gene in genes:
    term = f"{gene}[GENE]"
    counts[gene] = {"all": esearch_count(term), "hcm": esearch_count(term + ' AND "hypertrophic cardiomyopathy"[DIS]')}
    ids_by_gene[gene] = esearch_ids(term, retmax=10000)
    time.sleep(0.36)
for key, term in terms.items():
    try:
        counts[key] = esearch_count(term)
    except Exception as exc:
        counts[key] = f"error: {exc}"
(DATA / "clinvar_index_counts.json").write_text(json.dumps(counts, indent=2) + "\n")
write_json("clinvar_index_counts.json", counts)

all_ids = sorted({uid for ids in ids_by_gene.values() for uid in ids})
print("unique ClinVar UIDs across family", len(all_ids))
summaries = esummaries(all_ids, batch=400)
with (DATA / "clinvar_family_summaries.jsonl").open("w") as handle:
    for uid, record in sorted(summaries.items()):
        handle.write(json.dumps({"uid": uid, "record": record}, sort_keys=True) + "\n")
print("fetched summaries", len(summaries), "expected", len(all_ids))
(DATA / "clinvar_family_ids.json").write_text(json.dumps(ids_by_gene, indent=2) + "\n")

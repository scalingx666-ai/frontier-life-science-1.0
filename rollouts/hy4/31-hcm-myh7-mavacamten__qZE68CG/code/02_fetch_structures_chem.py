"""Fetch primary chemical, sequence, structural-coordinate and expression records."""
from __future__ import annotations
import json, time
from common import DATA, get

def save(url, path, params=None):
    target = DATA / path
    if target.exists() and target.stat().st_size > 100:
        print("cached", path, target.stat().st_size)
        return
    response = get(url, params, timeout=180)
    target.write_bytes(response.content)
    print("saved", path, len(response.content))
    time.sleep(0.15)

cid = "117761397"
save(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/MolecularFormula,CanonicalSMILES,IsomericSMILES,InChIKey,MolecularWeight/JSON",
     "pubchem_117761397_properties.json")
save(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/SDF", "pubchem_117761397.sdf")
save(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/synonyms/JSON", "pubchem_117761397_synonyms.json")
save("https://rest.uniprot.org/uniprotkb/P12883.fasta", "P12883.fasta")
save("https://rest.uniprot.org/uniprotkb/Q9BE39.fasta", "Q9BE39.fasta")
save("https://data.rcsb.org/rest/v1/core/chemcomp/XB2", "chemcomp_XB2.json")
save("https://files.rcsb.org/ligands/download/XB2_ideal.sdf", "XB2_ideal.sdf")

pdbs = ["8QYP", "8QYR", "8QYQ", "8QYU", "9GZ1", "9GZ2", "9YP9", "9YR7"]
for pdb in pdbs:
    save(f"https://data.rcsb.org/rest/v1/core/entry/{pdb}", f"entry_{pdb}.json")
    save(f"https://files.rcsb.org/download/{pdb}.cif", f"{pdb}.cif")
# Polymer entity IDs from entry metadata; fetch once for sequence/reference checks.
entities = {}
for pdb in pdbs:
    entry = json.loads((DATA / f"entry_{pdb}.json").read_text())
    ids = entry.get("rcsb_entry_container_identifiers", {}).get("polymer_entity_ids", [])
    entities[pdb] = ids
    for entity in ids:
        save(f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb}/{entity}", f"entity_{pdb}_{entity}.json")
    for entity in entry.get("rcsb_entry_container_identifiers", {}).get("non_polymer_entity_ids", []):
        save(f"https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pdb}/{entity}", f"nonpoly_{pdb}_{entity}.json")
(DATA / "pdb_entities.json").write_text(json.dumps(entities, indent=2) + "\n")

save("https://gtexportal.org/api/v2/reference/gene?geneId=MYH7&gencodeVersion=v26", "gtex_gene_MYH7.json")
save("https://gtexportal.org/api/v2/expression/geneExpression?gencodeId=ENSG00000092054.12&datasetId=gtex_v8&itemsPerPage=100000",
     "gtex_MYH7_expr_v8.json")
for study in ["GCST90435255", "GCST90435256"]:
    directory = "GCST90435001-GCST90436000"
    save(f"https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/{directory}/{study}/{study}.tsv.gz-meta.yaml",
         f"{study}_meta.yaml")

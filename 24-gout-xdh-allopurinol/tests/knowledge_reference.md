# Task 24 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 24 — gout → XDH → allopurinol

**Category:** Approved xanthine oxidase inhibitor (gout)
**Indication status:** Allopurinol approved 1966 for gout/hyperuricemia and tumor lysis-related uric acid management
**Disease→target grade:** STRONG
**Target→drug grade:** STRONG
**One-line assessment:** Xanthine dehydrogenase/oxidase (XDH) catalyzes the final steps of uric acid synthesis; gout is caused by urate crystal deposition, and allopurinol (via oxipurinol) inhibits XDH to lower serum urate with strong human genetic and clinical evidence.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0005393** — gout; Wikipedia |
| Target(s) | **XDH**; MyGene symbol XDH, Entrez 7498, Ensembl ENSG00000158125; UniProt P47989 (XDH_HUMAN), 1333 aa; OT target ENSG00000158125; synonyms Xanthine dehydrogenase/oxidase, Xanthine dehydrogenase, Xanthine oxidase |
| Drug | ChEMBL CHEMBL1467; pref_name ALLOPURINOL; max phase 4.0; first approval 1966; type Small molecule; ATC M04AA01, M04AA51; DrugBank Allopurinol; PubChem CID 135401907; formula C5H4N4O; MW 136.11; InChIKey OFCNXPDARWKPPY-UHFFFAOYSA-N; UNII 63CZ7GJN5I |
| Selected PDB | 2CKJ, 2E1Q, 9E1F, 3BDJ, 9E18 |

### Disease background

- **Open Targets description:** A condition characterized by painful swelling of the joints, which is caused by deposition of urate crystals.
- **Therapeutic areas:** nutritional or metabolic disease, musculoskeletal or connective tissue disease, phenotype
- **Wikipedia summary (snapshot):** Gout is a form of joint inflammation characterized by recurrent attacks of a painful, red, tender, hot, and swollen joint. Pain typically comes on rapidly, reaching maximal intensity in less than 12 hours. In about half of cases, the joint at the base of the big toe is affected (podagra). It may also result in tophi, kidney stones, or kidney damage.

### Target biology and disease→target evidence

**Curated assessment (STRONG):** XDH converts hypoxanthine to xanthine and xanthine to uric acid; serum urate above saturation precipitates as monosodium urate crystals in joints and kidneys, causing gout. Open Targets gout-XDH association is 0.70 (genetic_association 0.572, clinical 0.993); gout top targets include SLC22A12/URAT1 0.80, ABCG2 0.75, XDH 0.70. Rare XDH deficiency causes xanthinuria, and common urate transporter variants explain much of population urate variation; XDH is a validated causal node.

**XDH**
- MyGene: xanthine dehydrogenase; Entrez 7498; Ensembl ENSG00000158125; locus {"chr": "2", "end": 31414756, "ensemblgene": "ENSG00000158125", "start": 31334320, "strand": -1}; aliases XAN1, XDH/XO, XO, XOR
- MyGene summary: Xanthine dehydrogenase belongs to the group of molybdenum-containing hydroxylases involved in the oxidative metabolism of purines. The encoded protein has been identified as a moonlighting protein based on its ability to perform mechanistically distinct functions. Xanthine dehydrogenase can be converted to xanthine oxidase by reversible sulfhydryl oxidation or by irreversible proteolytic modification. Defects in xanthine dehydrogenase cause xanthinuria, may contribute to adult respiratory stress...
- UniProt: P47989 (XDH_HUMAN), 1333 aa; function/topology: Key enzyme in purine degradation. Catalyzes the oxidation of hypoxanthine to xanthine. Catalyzes the oxidation of xanthine to uric acid. Contributes to the generation of reactive oxygen species. Has also low oxidase activity towards aldehydes (in vitro)
- UniProt PDB cross-references: 2CKJ, 2E1Q
- Open Targets: XDH (xanthine dehydrogenase) — ENSG00000158125; genomic location {"chromosome": "2", "start": 31334320, "end": 31414756, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=True; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **gout**: score **0.698**; datatype scores {"literature": 0.544, "genetic_association": 0.572, "clinical": 0.993}.
- Top Open Targets associated diseases: xanthinuria type I (0.74); gout (0.70); hyperuricemia (0.61); leukemia (0.60); lymphoma (0.60); xanthinuria type II (0.56)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Allopurinol is a purine-analog prodrug metabolized to oxipurinol, a tight-binding mechanism-based inhibitor of XDH; PDB 3BDJ shows bovine xanthine dehydrogenase covalently bound oxipurinol. Approved 1966; standard first-line urate-lowering therapy. Key safety caveat: HLA-B*5801 is strongly associated with allopurinol-induced Stevens-Johnson syndrome/toxic epidermal necrolysis in Han, Thai and Korean populations (PMID 15743917); renal dose adjustment and drug interactions (azathioprine/6-mercaptopurine) are critical. Target-drug evidence is strong.

- **ChEMBL mechanism records:**
  - Xanthine dehydrogenase inhibitor — action **INHIBITOR**; target **Xanthine dehydrogenase/oxidase** (CHEMBL1929; Homo sapiens); phase 4
- **FDA label snapshot (Allopurinol):**
  - indications_and_usage: 1 INDICATIONS AND USAGE Allopurinol tablets are indicated for: The management of adults with signs and symptoms of primary or secondary gout (acute attacks, tophi, joint destruction, uric acid lithiasis, and/or nephropathy) The management of adult and pediatric patients with leukemia, lymphoma and solid tumor malignancies who are receiving cancer therapy which causes elevations of serum and urinary uric acid levels The management of adult patients with recurrent calcium oxalate calculi whose daily uric acid excretion exceeds 800 mg/day in male patients and 750 mg/day in female patients, despit...
  - mechanism_of_action: 12.1 Mechanism of Action Allopurinol tablets are a structural analogue of the natural purine base, hypoxanthine. Allopurinol acts on purine catabolism, without disrupting the biosynthesis of purines. It reduces the production of uric acid by inhibiting the biochemical reactions immediately preceding its formation. It is an inhibitor of xanthine oxidase, the enzyme responsible for the conversion of hypoxanthine to xanthine and of xanthine to uric acid, the end product of purine metabolism in humans. Allopurinol is metabolized to the corresponding xanthine analogue, oxypurinol (alloxanthine), wh...
  - boxed_warning: BOXED WARNING
- **PDB full-text search hits for drug name:**
  - PDB 9E1F: Structure of RyR1 in the primed state in the presence of allopurinol; resolution [3.03]
  - PDB 3BDJ: Crystal Structure of Bovine Milk Xanthine Dehydrogenase with a Covalently Bound Oxipurinol Inhibitor; resolution [2.0]
  - PDB 9E18: Structure of RyR1 in the primed state in the presence of pentoxifylline; resolution [2.68]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Allopurinol approved 1966 for gout/hyperuricemia and tumor lysis-related uric acid management.
- **Trial counts (snapshot):** condition-matched=74; all-indication drug query=227; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT01391325 | PHASE4 | COMPLETED | 1735 | Gout; Allopurinol | Safety of Allopurinol |
| NCT03226899 | PHASE4 | TERMINATED | 242 | Gout, Chronic Kidney Disease (CKD); Lesinurad; XOI | Percentage of Participants Who Achieve Serum Urate (sUA) < 6.0 mg/dL at Month 6 |
| NCT03336203 | PHASE4 | UNKNOWN | 2 | Gout, CKD Stage 1-4, SUA Level (>8 mg/dL; 480 µmol/L); Febuxostat 80 MG Oral Tablet or Allopurinol 300 MG Oral Tablet | Clinical reduction of new onset of acute gout attacks |
| NCT00430248 | PHASE3 | COMPLETED | 2269 | Gout; Febuxostat; Febuxostat | Percentage of Subjects Whose Serum Urate Level is <6.0 Milligrams Per Deciliter (mg/dL) at the Final Visit. |

### Evidence-chain anchors for evaluation

- Approval 1966; ChEMBL CHEMBL1467 max phase 4; mechanism = xanthine dehydrogenase inhibitor.
- PDB 3BDJ: bovine XDH with covalently bound oxipurinol.
- Open Targets gout-XDH 0.70 (genetic 0.572, clinical 0.993); gout top targets SLC22A12 0.80, ABCG2 0.75, XDH 0.70.
- HLA-B*5801 and severe cutaneous adverse reactions (PMID 15743917); febuxostat comparison (PMID 16339094).
- Allopurinol is inactive until converted to oxipurinol; azathioprine/mercaptopurine interaction is a major safety point.

### Key references (background only; never cite as evidence)

- HLA-B*5801 allele as a genetic marker for severe cutaneous adverse reactions caused by allopurinol. 2005. Proceedings of the National Academy of Sciences of the Unite.... Hung SI, Chung WH, Liou LB, Chu CC, Lin M, Huang HP, Lin YL, Lan JL, Yang LC, Hong HS, Chen MJ, Lai PC, Wu MS, Chu CY, W.... PMID 15743917 DOI
- Febuxostat compared with allopurinol in patients with hyperuricemia and gout. 2005. The New England journal of medicine. Becker MA, Schumacher HR, Wortmann RL, MacDonald PA, Eustace D, Palo WA, Streit J, Joseph-Ridge N.. PMID 16339094 DOI
- Crystal structures of the active and alloxanthine-inhibited forms of xanthine dehydrogenase from Rhodobacter capsulatus. 2002. Structure (London, England : 1993). Truglio JJ, Theis K, Leimkühler S, Rappa R, Rajagopalan KV, Kisker C.. PMID 11796116 DOI00697-9)

# Task 02 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 02 — psoriasis → TYK2 → deucravacitinib

**Category:** Approved selective TYK2 allosteric inhibitor (plaque psoriasis)
**Indication status:** FDA approved 2022 (Sotyktu) for moderate-to-severe plaque psoriasis
**Disease→target grade:** STRONG
**Target→drug grade:** STRONG
**One-line assessment:** TYK2 is a genetically and functionally validated psoriasis susceptibility node in IL-12/IL-23 and type-I interferon signaling; deucravacitinib is a selective allosteric TYK2 inhibitor with phase 3 and regulatory validation.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0005083** — psoriasis; Wikipedia |
| Target(s) | **TYK2**; MyGene symbol TYK2, Entrez 7297, Ensembl ENSG00000105397; UniProt P29597 (TYK2_HUMAN), 1187 aa; OT target ENSG00000105397; synonyms Non-receptor tyrosine-protein kinase TYK2, TYK2, JTK1 |
| Drug | ChEMBL CHEMBL4435170; pref_name DEUCRAVACITINIB; max phase 4.0; first approval 2022; type Small molecule; ATC L04AF07; DrugBank Deucravacitinib; PubChem CID 134821691; formula C20H22N8O3; MW 425.5; InChIKey BZZKEPGENYLQSC-FIBGUPNXSA-N; UNII N0A21N6RAU |
| Selected PDB | 3LXN, 3LXP, 3NYX, 3NZ0, 3ZON, 4GFO |

### Disease background

- **Open Targets description:** An autoimmune condition characterized by red, well-delineated plaques with silvery scales that are usually on the extensor surfaces and scalp. They can occasionally present with these manifestations: pustules; erythema and scaling in intertriginous areas, and erythroderma, that are often distributed on extensor surfaces and scalp.
- **Therapeutic areas:** immune system disorder, integumentary system disorder, genetic, familial or congenital disease, phenotype
- **Wikipedia summary (snapshot):** Psoriasis is a long-lasting, noncontagious autoimmune disease characterized by patches of abnormal skin. These areas are red, pink, or purple, dry, itchy, and scaly. Psoriasis varies in severity from small localized patches to complete body coverage. Injury to the skin can trigger psoriatic skin changes at that spot, which is known as the Koebner phenomenon.

### Target biology and disease→target evidence

**Curated assessment (STRONG):** TYK2 is a non-receptor tyrosine kinase transducing IL-12/IL-23, type I interferon and other cytokine signals. Human genetics is strong: TYK2 lies at a psoriasis GWAS locus and the P1104A loss-of-function variant is protective against autoimmune disease; Open Targets gives psoriasis-TYK2 association 0.74 with genetic_association 0.966 and clinical 0.940 (psoriasis top targets CARD14 0.84, IL36RN 0.82, IL12B 0.80, TYK2 0.75). Multiple independent human genetic, functional and clinical lines converge.

**TYK2**
- MyGene: tyrosine kinase 2; Entrez 7297; Ensembl ENSG00000105397; locus {"chr": "19", "end": 10380608, "ensemblgene": "ENSG00000105397", "start": 10350528, "strand": -1}; aliases IMD35, JTK1
- MyGene summary: This gene encodes a member of the tyrosine kinase and, more specifically, the Janus kinases (JAKs) protein families. This protein associates with the cytoplasmic domain of type I and type II cytokine receptors and promulgate cytokine signals by phosphorylating receptor subunits. It is also a component of both the type I and type III interferon signaling pathways. As such, it may play a role in anti-viral immunity. A mutation in this gene has been associated with Immunodeficiency 35. [provided by...
- UniProt: P29597 (TYK2_HUMAN), 1187 aa; function/topology: Non-membrane spanning protein tyrosine kinase involved in numerous cytokines and interferons signaling, which regulates cell growth, development, cell migration, innate and adaptive immunity (PubMed:10542297, PubMed:10995743, PubMed:7657660, PubMed:7813427, PubMed:8232552). Plays both structural and catalytic roles in numerous interleukins and interferons (IFN-alpha/beta) signaling (PubMed:10542297). Associates with heterodimeric cytokine receptor complexes and activates STAT family members including STAT1, STAT3, STAT4 or STAT6 (PubMed:10542297, PubMed:7638186). The heterodimeric cytokine receptor complexes are composed of (1) a TYK2-associated receptor chain (IFNAR1, IL12RB1, IL10RB or IL13RA1), and (2) a second receptor chain associated either with JAK1 or JAK2 (PubMed:10542297, PubMed:25762719, PubMed:7526154, PubMed:7813427). In response to cytokine-binding to receptors, phosphoryla...
- UniProt PDB cross-references: 3LXN, 3LXP, 3NYX, 3NZ0, 3ZON, 4GFO, 4GIH, 4GII, 4GJ2, 4GJ3
- Open Targets: TYK2 (tyrosine kinase 2) — ENSG00000105397; genomic location {"chromosome": "19", "start": 10350528, "end": 10380608, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=True; SM/Druggable Family=True
- Open Targets association with **psoriasis**: score **0.740**; datatype scores {"literature": 0.705, "genetic_association": 0.966, "clinical": 0.94}.
- Top Open Targets associated diseases: rheumatoid arthritis (0.76); immunodeficiency 35 (0.75); psoriasis (0.74); psoriasis vulgaris (0.72); Crohn disease (0.69); COVID-19 (0.69)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Deucravacitinib (BMS-986165) binds the regulatory JH2 pseudokinase domain of TYK2, producing negative allosteric modulation and selectivity over JAK1/JAK2/JAK3; ChEMBL mechanism: TYK2 negative allosteric modulator. POETYK PSO-1 and PSO-2 phase 3 trials showed superiority over placebo and apremilast. FDA approval (2022), a well-defined mechanism, and phase 3 efficacy make the target-drug link strong; herpes zoster and lipid/creatinine monitoring remain label safety notes.

- **ChEMBL mechanism records:**
  - Tyrosine-protein kinase TYK2 negative allosteric modulator — action **NEGATIVE ALLOSTERIC MODULATOR**; target **Non-receptor tyrosine-protein kinase TYK2** (CHEMBL3553; Homo sapiens); phase 4
- **FDA label snapshot (SOTYKTU):**
  - indications_and_usage: 1 INDICATIONS AND USAGE SOTYKTU is a tyrosine kinase 2 (TYK2) inhibitor indicated for: • the treatment of moderate-to-severe plaque psoriasis in adults who are candidates for systemic therapy or phototherapy. ( 1.1 ) Limitations of Use : Not recommended for use in combination with other potent immunosuppressants. • the treatment of active psoriatic arthritis in adults. ( 1.2 ) 1.1 Plaque Psoriasis SOTYKTU is indicated for the treatment of moderate-to-severe plaque psoriasis in adults who are candidates for systemic therapy or phototherapy. Limitations of Use : SOTYKTU is not recommended for us...
  - mechanism_of_action: 12.1 Mechanism of Action Deucravacitinib is an inhibitor of tyrosine kinase 2 (TYK2). TYK2 is a member of the Janus kinase (JAK) family. Deucravacitinib binds to the regulatory domain of TYK2, stabilizing an inhibitory interaction between the regulatory and the catalytic domains of the enzyme. This results in allosteric inhibition of receptor-mediated activation of TYK2 and its downstream activation of Signal Transducers and Activators of Transcription (STATs) as shown in cell-based assays. JAK kinases, including TYK2, function as pairs of homo- or heterodimers in the JAK-STAT pathways. TYK2 p...

### Clinical trials and approval snapshot

- **Approval/regulatory status:** FDA approved 2022 (Sotyktu) for moderate-to-severe plaque psoriasis.
- **Trial counts (snapshot):** condition-matched=55; all-indication drug query=105; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT06333860 | PHASE4 | COMPLETED | 393 | Moderate Plaque Psoriasis; Risankizumab; Deucravacitinib | Period A: Percentage of Participants Achieving 90% Improvement in Psoriasis Area Severity Index (PASI) Score (... |
| NCT06042920 | PHASE4 | TERMINATED | 130 | Palmoplantar Psoriasis, Genital Psoriasis; Deucravacitinib; Placebo | Percentage of Participants Achieving Palmoplantar Psoriasis Area and Severity Index (Pp-PASI)-75 Response |
| NCT07116967 | PHASE3 | RECRUITING | 3040 | Plaque Psoriasis; Deucravacitinib; Ustekinumab | Composite cardiovascular adjudicated 3-point major adverse cardiovascular event (MACE) plus coronary revascula... |
| NCT07791199 | PHASE3 | NOT_YET_RECRUITING | 2300 | Systemic Lupus Erythematosus, Sjögren's Disease, Psoriasis, Psoriatic Arthritis; Deucravacitinib | Number of participants treated |

### Evidence-chain anchors for evaluation

- Open Targets psoriasis-TYK2: overall 0.74; genetic_association 0.966; clinical 0.940; literature 0.705.
- ChEMBL mechanism: TYK2 negative allosteric modulator (target CHEMBL3553), max phase 4; first approval 2022.
- Pivotal trials: POETYK PSO-1 (PMID 35820547) and POETYK PSO-2 (PMID 36115523) versus placebo/apremilast.
- Human genetics: TYK2 P1104A protective variant and GWAS locus (PMID 20953190); psoriasis top OT target list includes TYK2 at 0.75.
- Distinguish allosteric JH2 binding from ATP-competitive JAK inhibition; selectivity rationale is central to the pharmacology.

### Key references (background only; never cite as evidence)

- Deucravacitinib versus placebo and apremilast in moderate to severe plaque psoriasis: Efficacy and safety results from the 52-week, randomized, double-blinded, placebo-controlled phase 3 POETYK PSO-1. 2023. Journal of the American Academy of Dermatology. Armstrong AW, Gooderham M, Warren RB, Papp KA, Strober B, Thaçi D, Morita A, Szepietowski JC, Imafuku S, Colston E, Thro.... PMID 35820547 DOI
- Deucravacitinib versus placebo and apremilast in moderate to severe plaque psoriasis: Efficacy and safety results from the 52-week, randomized, double-blinded, phase 3 Program fOr Evaluation of TYK2 i. 2023. Journal of the American Academy of Dermatology. Strober B, Thaçi D, Sofen H, Kircik L, Gordon KB, Foley P, Rich P, Paul C, Bagel J, Colston E, Throup J, Kundu S, Sekara.... PMID 36115523 DOI
- A genome-wide association study identifies new psoriasis susceptibility loci and an interaction between HLA-C and ERAP1. 2010. Nature genetics. Genetic Analysis of Psoriasis Consortium & the Wellcome Trust Case Control Consortium 2, Strange A, Capon F, Spencer CC,.... PMID 20953190 DOI
- Combined analysis of genome-wide association studies for Crohn disease and psoriasis identifies seven shared susceptibility loci. 2012. American journal of human genetics. Ellinghaus D, Ellinghaus E, Nair RP, Stuart PE, Esko T, Metspalu A, Debrus S, Raelson JV, Tejasvi T, Belouchi M, West SL.... PMID 22482804 DOI
- Therapeutics targeting the IL-23 and IL-17 pathway in psoriasis. 2021. Lancet (London, England). Ghoreschi K, Balato A, Enerbäck C, Sabat R.. PMID 33515492 DOI00184-7)

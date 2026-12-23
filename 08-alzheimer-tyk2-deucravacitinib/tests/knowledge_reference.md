# Task 08 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 08 — Alzheimer's disease with TDP-43 pathology → TYK2 → deucravacitinib

**Category:** Emerging neuroimmune hypothesis; TYK2 allosteric inhibitor in AD with TDP-43 pathology
**Indication status:** Deucravacitinib approved for plaque psoriasis (2022); no Alzheimer's disease trials in snapshot
**Disease→target grade:** MODERATE
**Target→drug grade:** MODERATE
**One-line assessment:** TYK2 is emerging as a tau/neuroinflammation regulator in AD with TDP-43 pathology (tau Tyr29 phosphorylation, microglial neuroinflammation), but human AD genetics are weak and deucravacitinib has no demonstrated brain target engagement or AD clinical data.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0004975** — Alzheimer disease; Wikipedia |
| Target(s) | **TYK2**; MyGene symbol TYK2, Entrez 7297, Ensembl ENSG00000105397; UniProt P29597 (TYK2_HUMAN), 1187 aa; OT target ENSG00000105397; synonyms Non-receptor tyrosine-protein kinase TYK2, TYK2, JTK1 |
| Drug | ChEMBL CHEMBL4435170; pref_name DEUCRAVACITINIB; max phase 4.0; first approval 2022; type Small molecule; ATC L04AF07; DrugBank Deucravacitinib; PubChem CID 134821691; formula C20H22N8O3; MW 425.5; InChIKey BZZKEPGENYLQSC-FIBGUPNXSA-N; UNII N0A21N6RAU |
| Selected PDB | 3LXN, 3LXP, 3NYX, 3NZ0, 3ZON, 4GFO |

### Disease background

- **Open Targets description:** A progressive, neurodegenerative disease characterized by loss of function and death of nerve cells in several areas of the brain leading to loss of cognitive function such as memory and language.
- **Therapeutic areas:** psychiatric disorder, nervous system disorder, phenotype
- **Wikipedia summary (snapshot):** Alzheimer's disease (AD) is a neurodegenerative disease and is the most common cause of dementia, accounting for around 60–70% of cases. The most common early symptom is difficulty in remembering recent events. As the disease advances, symptoms can include problems with language, disorientation, mood swings, loss of motivation, self-neglect, and behavioral issues. As a person's condition declines, they often withdraw from family and society. Gradually, bodily functions are lost, ultimately leading to death. The median life expectancy following diagnosis of dementia is three to twelve years. Co-occurring movement disorder, also known as extrapyramidal signs, multiplies risk of death by 1.6.

### Target biology and disease→target evidence

**Curated assessment (MODERATE):** TYK2 phosphorylates tau at Tyr29, promotes tau stabilization/aggregation and impairs autophagic clearance in human cells and P301S tau-transgenic mice; Tyk2 knockdown reduced tau and gliosis (PMID 39528671). A 2026 study reports TYK2-mediated neuroinflammation in AD brains with TDP-43 pathology (PMID 41832177), and Tyk2/STAT3 signaling has been linked to amyloid-induced neuronal death (PMID 20484629). Open Targets shows no AD-TYK2 association among top targets (APP/PSEN1/PSEN2/APOE dominate), and TYK2's strong human genetics are in autoimmune/psoriasis rather than AD; disease-target evidence is emerging preclinical.

**TYK2**
- MyGene: tyrosine kinase 2; Entrez 7297; Ensembl ENSG00000105397; locus {"chr": "19", "end": 10380608, "ensemblgene": "ENSG00000105397", "start": 10350528, "strand": -1}; aliases IMD35, JTK1
- MyGene summary: This gene encodes a member of the tyrosine kinase and, more specifically, the Janus kinases (JAKs) protein families. This protein associates with the cytoplasmic domain of type I and type II cytokine receptors and promulgate cytokine signals by phosphorylating receptor subunits. It is also a component of both the type I and type III interferon signaling pathways. As such, it may play a role in anti-viral immunity. A mutation in this gene has been associated with Immunodeficiency 35. [provided by...
- UniProt: P29597 (TYK2_HUMAN), 1187 aa; function/topology: Non-membrane spanning protein tyrosine kinase involved in numerous cytokines and interferons signaling, which regulates cell growth, development, cell migration, innate and adaptive immunity (PubMed:10542297, PubMed:10995743, PubMed:7657660, PubMed:7813427, PubMed:8232552). Plays both structural and catalytic roles in numerous interleukins and interferons (IFN-alpha/beta) signaling (PubMed:10542297). Associates with heterodimeric cytokine receptor complexes and activates STAT family members including STAT1, STAT3, STAT4 or STAT6 (PubMed:10542297, PubMed:7638186). The heterodimeric cytokine receptor complexes are composed of (1) a TYK2-associated receptor chain (IFNAR1, IL12RB1, IL10RB or IL13RA1), and (2) a second receptor chain associated either with JAK1 or JAK2 (PubMed:10542297, PubMed:25762719, PubMed:7526154, PubMed:7813427). In response to cytokine-binding to receptors, phosphoryla...
- UniProt PDB cross-references: 3LXN, 3LXP, 3NYX, 3NZ0, 3ZON, 4GFO, 4GIH, 4GII, 4GJ2, 4GJ3
- Open Targets: TYK2 (tyrosine kinase 2) — ENSG00000105397; genomic location {"chromosome": "19", "start": 10350528, "end": 10380608, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=True; SM/Druggable Family=True
- Open Targets association with **Alzheimer disease**: not in the top 30 target-associated diseases for this target in the snapshot.
- Top Open Targets associated diseases: rheumatoid arthritis (0.76); immunodeficiency 35 (0.75); psoriasis (0.74); psoriasis vulgaris (0.72); Crohn disease (0.69); COVID-19 (0.69)

### Drug pharmacology and target→drug evidence

**Curated assessment (MODERATE):** Deucravacitinib is a selective allosteric TYK2 JH2-domain inhibitor approved for psoriasis (2022); ChEMBL mechanism is TYK2 negative allosteric modulator. Biochemical target engagement for TYK2 is strong, but CNS penetration and target engagement in human AD brain are unproven; no AD clinical trials are registered. Whether a peripherally approved TYK2 inhibitor can reach therapeutic brain exposure without toxicity remains an open gap.

- **ChEMBL mechanism records:**
  - Tyrosine-protein kinase TYK2 negative allosteric modulator — action **NEGATIVE ALLOSTERIC MODULATOR**; target **Non-receptor tyrosine-protein kinase TYK2** (CHEMBL3553; Homo sapiens); phase 4
- **FDA label snapshot (SOTYKTU):**
  - indications_and_usage: 1 INDICATIONS AND USAGE SOTYKTU is a tyrosine kinase 2 (TYK2) inhibitor indicated for: • the treatment of moderate-to-severe plaque psoriasis in adults who are candidates for systemic therapy or phototherapy. ( 1.1 ) Limitations of Use : Not recommended for use in combination with other potent immunosuppressants. • the treatment of active psoriatic arthritis in adults. ( 1.2 ) 1.1 Plaque Psoriasis SOTYKTU is indicated for the treatment of moderate-to-severe plaque psoriasis in adults who are candidates for systemic therapy or phototherapy. Limitations of Use : SOTYKTU is not recommended for us...
  - mechanism_of_action: 12.1 Mechanism of Action Deucravacitinib is an inhibitor of tyrosine kinase 2 (TYK2). TYK2 is a member of the Janus kinase (JAK) family. Deucravacitinib binds to the regulatory domain of TYK2, stabilizing an inhibitory interaction between the regulatory and the catalytic domains of the enzyme. This results in allosteric inhibition of receptor-mediated activation of TYK2 and its downstream activation of Signal Transducers and Activators of Transcription (STATs) as shown in cell-based assays. JAK kinases, including TYK2, function as pairs of homo- or heterodimers in the JAK-STAT pathways. TYK2 p...

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Deucravacitinib approved for plaque psoriasis (2022); no Alzheimer's disease trials in snapshot.
- **Trial counts (snapshot):** condition-matched=0; all-indication drug query=105; source=drug-only (all indications).

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT08007376 | PHASE4 | ENROLLING_BY_INVITATION | 120 | Moderate to Severe Chronic Plaque Psoriasis; Deucravacitinib; Methotrexate | 75 or above PASI improvement |
| NCT07915492 | PHASE4 | ACTIVE_NOT_RECRUITING | 106 | Psoriasis; Participants in group B will receive Methotrexate ,10mg tablets , once weekly fo... | Change in Psoriasis Area and Severity Index (PASI) |
| NCT07116967 | PHASE3 | RECRUITING | 3040 | Plaque Psoriasis; Deucravacitinib; Ustekinumab | Composite cardiovascular adjudicated 3-point major adverse cardiovascular event (MACE) plus coronary revascula... |
| NCT07791199 | PHASE3 | NOT_YET_RECRUITING | 2300 | Systemic Lupus Erythematosus, Sjögren's Disease, Psoriasis, Psoriatic Arthritis; Deucravacitinib | Number of participants treated |
- **Condition-matched query returned 0 studies:** query.intr=deucravacitinib, query.cond=Alzheimer disease
- **All-indication studies (not this indication):**
  - NCT08007376 — Deucravacitinib Versus Methotrexate in Moderate to Severe Plaque Psoriasis (ENROLLING_BY_INVITATION; PHASE4)
  - NCT07915492 — Comparison of Efficacy and Safety of Deucravacitinib Versus Methotrexate in the Treatment of Moderate-to-Severe Plaque Psoriasis . (ACTIVE_NOT_RECRUITING; PHASE4)

### Evidence-chain anchors for evaluation

- TYK2 phosphorylates tau Tyr29 and regulates tau aggregation in P301S mice (PMID 39528671).
- TYK2 neuroinflammation in AD brains with TDP-43 pathology (PMID 41832177); Tyk2/STAT3 in Abeta toxicity (PMID 20484629).
- Open Targets AD top targets APP 0.87, PSEN1 0.87, PSEN2 0.82, APOE 0.79; TYK2 not in top AD associations.
- Deucravacitinib approved 2022 for psoriasis; max phase 4; no AD condition-matched trials (0).
- Report should separate target biology (TYK2/tau) from CNS pharmacology and disease genetics.

### Key references (background only; never cite as evidence)

- TYK2 mediates neuroinflammation in Alzheimer's disease brains with TDP-43 pathology. 2026. Nature communications. König LE, Rodriguez S, Hug C, Daneshvari S, Chung A, Appleman M, Tsai M, Bradshaw GA, Sahin A, Song Y, Zhou G, Eisert RJ.... PMID 41832177 DOI
- TYK2 regulates tau levels, phosphorylation and aggregation in a tauopathy mouse model. 2024. Nature neuroscience. Kim J, Tadros B, Liang YH, Kim Y, Lasagna-Reeves C, Sonn JY, Chung DC, Hyman B, Holtzman DM, Zoghbi HY.. PMID 39528671 DOI
- Tyk2/STAT3 signaling mediates beta-amyloid-induced neuronal cell death: implications in Alzheimer's disease. 2010. The Journal of neuroscience : the official journal of the So.... Wan J, Fu AK, Ip FC, Ng HK, Hugon J, Page G, Wang JH, Lai KO, Wu Z, Ip NY.. PMID 20484629 DOI
- Review of Promising Off-Label Use of Deucravacitinib. 2025. International journal of molecular sciences. Mima Y, Yamamoto M, Iozumi K.. PMID 41096715 DOI

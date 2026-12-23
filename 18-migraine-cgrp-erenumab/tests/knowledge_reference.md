# Task 18 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 18 — episodic migraine → CALCRL/RAMP1 → erenumab

**Category:** Approved CGRP receptor monoclonal antibody (episodic/chronic migraine prevention)
**Indication status:** Erenumab (Aimovig) FDA approved 2018 for preventive treatment of migraine in adults
**Disease→target grade:** STRONG
**Target→drug grade:** STRONG
**One-line assessment:** CGRP signaling through the CALCRL/RAMP1 receptor is a clinically validated migraine pathway; erenumab binds the CGRP receptor and prevents episodic/chronic migraine attacks, with the main nuance that human genetic contribution to migraine is polygenic rather than Mendelian.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0005277** — migraine disorder; Wikipedia |
| Target(s) | **CALCRL**; MyGene symbol CALCRL, Entrez 10203, Ensembl ENSG00000064989; UniProt Q16602 (CALRL_HUMAN), 461 aa; OT target ENSG00000064989; synonyms Calcitonin gene-related peptide type 1 receptor, CGRP type 1 receptor, CRLR<br>**RAMP1**; MyGene symbol RAMP1, Entrez 10267, Ensembl ENSG00000132329; UniProt O60894 (RAMP1_HUMAN), 148 aa; OT target ENSG00000132329; synonyms Receptor activity-modifying protein 1, CRLR activity-modifying protein 1, RAMP1 |
| Drug | ChEMBL CHEMBL3833329; pref_name ERENUMAB; max phase 4.0; first approval 2018; type Antibody; ATC N02CD01 |
| Selected PDB | 3AQF, 3N7P, 3N7R, 3N7S, 4RWF, 4RWG, 2YX8, 5V6Y, 6UMI, 6UMJ |

### Disease background

- **Open Targets description:** A common, severe type of vascular headache often associated with increased sympathetic activity, resulting in nausea, vomiting, and light sensitivity.
- **Therapeutic areas:** nervous system disorder, cardiovascular disorder
- **Wikipedia summary (snapshot):** Migraine is a neurological disorder that causes moderate-to-severe headaches. The pain often affects one side of the head, but can affect both. It is generally associated with nausea, light sensitivity and sound sensitivity. Other symptoms may include dizziness, vomiting, and difficulty thinking. In some cases, a migraine attack begins with a period of sensory disturbance known as an aura. Some people experience occasional attacks, while others have frequent headaches. In some cases, frequent use of pain medications may lead to medication overuse headache.

### Target biology and disease→target evidence

**Curated assessment (STRONG):** Calcitonin gene-related peptide (CGRP) is released from trigeminal neurons and activates the heterodimeric CGRP receptor composed of CALCRL and RAMP1, driving neurogenic inflammation and pain transmission. Open Targets migraine association is 0.609 for CALCRL (clinical 0.990) and 0.571 for RAMP1 (clinical 0.912); migraine top targets are SCN1A/ATP1A2/CACNA1A (0.85-0.86) and CALCA/CALCB; CALCRL/RAMP1 have modest genetic association but strong pharmacologic target validation. Disease-target evidence is strong at the pathway level, not from a single Mendelian locus.

**CALCRL**
- MyGene: calcitonin receptor like receptor; Entrez 10203; Ensembl ENSG00000064989; locus {"chr": "2", "end": 187448506, "ensemblgene": "ENSG00000064989", "start": 187341946, "strand": -1}; aliases CGRPR, CRLR, LMPHM8
- MyGene summary: Enables adrenomedullin binding activity; adrenomedullin receptor activity; and calcitonin gene-related peptide receptor activity. Involved in several processes, including G protein-coupled receptor signaling pathway; cellular response to sucrose stimulus; and receptor internalization. Located in endoplasmic reticulum; endosome; and lysosome. Part of CGRP receptor complex and adrenomedullin receptor complex. Colocalizes with plasma membrane. Implicated in hereditary lymphedema. [provided by Allia...
- UniProt: Q16602 (CALRL_HUMAN), 461 aa; function/topology: G protein-coupled receptor which specificity is determined by its interaction with receptor-activity-modifying proteins (RAMPs) (PubMed:32296767, PubMed:33602864, PubMed:8626685). Together with RAMP1, form the receptor complex for calcitonin-gene-related peptides CALCA/CGRP1 and CALCB/CGRP2 (PubMed:33602864). Together with RAMP2 or RAMP3, function as receptor complexes for adrenomedullin (ADM and ADM2) (PubMed:32296767, PubMed:9620797). Ligand binding causes a conformation change that triggers signaling via guanine nucleotide-binding proteins (G proteins) and modulates the activity of downstream effectors. Activates cAMP-dependent pathway (PubMed:32296767, PubMed:8626685)
- UniProt PDB cross-references: 3AQF, 3N7P, 3N7R, 3N7S, 4RWF, 4RWG, 5V6Y, 6D1U, 6E3Y, 6UMG
- Open Targets: CALCRL (calcitonin receptor like receptor) — ENSG00000064989; genomic location {"chromosome": "2", "start": 187341946, "end": 187448506, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **migraine disorder**: score **0.609**; datatype scores {"literature": 0.239, "clinical": 0.99}.
- Top Open Targets associated diseases: migraine disorder (0.61); lymphatic malformation 8 (0.42); hypertensive disorder (0.40); Non-immune hydrops fetalis (0.37); hyperprolactinemia (0.37); Tachycardia (0.35)

**RAMP1**
- MyGene: receptor activity modifying protein 1; Entrez 10267; Ensembl ENSG00000132329; locus {"chr": "2", "end": 237923438, "ensemblgene": "ENSG00000132329", "start": 237858893, "strand": 1}; aliases n/a
- MyGene summary: The protein encoded by this gene is a member of the RAMP family of single-transmembrane-domain proteins, called receptor (calcitonin) activity modifying proteins (RAMPs). RAMPs are type I transmembrane proteins with an extracellular N terminus and a cytoplasmic C terminus. RAMPs are required to transport calcitonin-receptor-like receptor (CRLR) to the plasma membrane. CRLR, a receptor with seven transmembrane domains, can function as either a calcitonin-gene-related peptide (CGRP) receptor or an...
- UniProt: O60894 (RAMP1_HUMAN), 148 aa; function/topology: Accessory protein that interacts with and modulates the function of G protein-coupled receptors including calcitonin gene-related peptide type 1 receptor (CALCRL) and calcitonin receptor (CALCR) (PubMed:33602864, PubMed:9620797, PubMed:35324283, PubMed:38603770). Required for the transport of CALCRL to the plasma membrane (PubMed:9620797). Together with CALCRL, form the receptor complex for the calcitonin gene-related peptides CGRP1/CALCA and CGRP2/CALCB (PubMed:33602864, PubMed:9620797). Together with CALCR, form the AMYR1 receptor complex for amylin/IAPP and CGRP1/CALCA (PubMed:35324283, PubMed:38603770)
- UniProt PDB cross-references: 2YX8, 3N7P, 3N7R, 3N7S, 4RWG, 5V6Y, 6D1U, 6E3Y, 6UMG, 6ZHO
- Open Targets: RAMP1 (receptor activity modifying protein 1) — ENSG00000132329; genomic location {"chromosome": "2", "start": 237858893, "end": 237923438, "strand": "POSITIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **migraine disorder**: score **0.571**; datatype scores {"literature": 0.544, "clinical": 0.912}.
- Top Open Targets associated diseases: migraine disorder (0.57); type 1 diabetes mellitus (0.39); diabetes mellitus (0.37); type 2 diabetes mellitus (0.33); adolescent idiopathic scoliosis (0.28); Hyperglycemia (0.26)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Erenumab is a fully human monoclonal antibody against the CGRP receptor (CALCRL/RAMP1), blocking CGRP binding; PDB 6UMH/6UMI/6UMJ are erenumab Fab structures. STRIVE showed reduced monthly migraine days versus placebo in episodic migraine (PMID 29171821), and a chronic migraine trial was positive (PMID 28460892); FDA approved 2018. Adverse events include injection-site reactions, constipation and hypertension/cardiovascular warnings. Target engagement and clinical efficacy are strong.

- **ChEMBL mechanism records:**
  - Calcitonin gene-related peptide type 1 receptor antagonist — action **ANTAGONIST**; target **Calcitonin gene-related peptide type 1 receptor** (CHEMBL3798; Homo sapiens); phase 4; comment: Binds to the CGRP receptor and inhibits the function of CGRP.
- **FDA label snapshot (AIMOVIG):**
  - indications_and_usage: 1 INDICATIONS AND USAGE AIMOVIG is indicated for the preventive treatment of migraine in adults. AIMOVIG is a calcitonin gene-related peptide receptor antagonist indicated for the preventive treatment of migraine in adults. ( 1 )
  - mechanism_of_action: 12.1 Mechanism of Action Erenumab-aooe is a human monoclonal antibody that binds to the calcitonin gene-related peptide (CGRP) receptor and antagonizes CGRP receptor function.
- **PDB full-text search hits for drug name:**
  - PDB 6UMI: Crystal structure of erenumab Fab-b; resolution [2.4]
  - PDB 6UMJ: Crystal structure of erenumab Fab-c; resolution [2.7]
  - PDB 6UMH: Crystal structure of erenumab Fab-a; resolution [2.15]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Erenumab (Aimovig) FDA approved 2018 for preventive treatment of migraine in adults.
- **Trial counts (snapshot):** condition-matched=66; all-indication drug query=85; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT04825678 | PHASE4 | COMPLETED | 240 | Migraine; Erenumab | Mean Change From Baseline in the Treatment Satisfaction Questionnaire for Medication (TSQM) Overall Satisfacti... |
| NCT03977649 | PHASE4 | COMPLETED | 62 | Migraine Disorders; erenumab; placebo | z-score maps change difference between-treatment-groups |
| NCT03773562 | PHASE4 | COMPLETED | 50 | Migraine; Erenumab | Resting State Functional Connectivity |
| NCT05284019 | PHASE4 | TERMINATED | 32 | Migraine; Eptinezumab; Erenumab | Change From Baseline in Patient-informed Most Bothersome Symptom (PI-MBS) Score at Week 24 |

### Evidence-chain anchors for evaluation

- Approval 2018; Aimovig indication: preventive treatment of migraine in adults.
- STRIVE phase 3 episodic migraine (PMID 29171821); chronic migraine trial (PMID 28460892).
- Open Targets CALCRL 0.609 (clinical 0.990), RAMP1 0.571 (clinical 0.912); migraine top targets SCN1A/ATP1A2/CACNA1A 0.85-0.86.
- PDB 6UMH/6UMI/6UMJ: erenumab Fab structures.
- CGRP receptor is a heterodimer of CALCRL and RAMP1; blocking the receptor differs from anti-CGRP ligand antibodies.

### Key references (background only; never cite as evidence)

- A Controlled Trial of Erenumab for Episodic Migraine. 2017. The New England journal of medicine. Goadsby PJ, Reuter U, Hallström Y, Broessner G, Bonner JH, Zhang F, Sapra S, Picard H, Mikol DD, Lenz RA.. PMID 29171821 DOI
- Safety and efficacy of erenumab for preventive treatment of chronic migraine: a randomised, double-blind, placebo-controlled phase 2 trial. 2017. The Lancet. Neurology. Tepper S, Ashina M, Reuter U, Brandes JL, Doležil D, Silberstein S, Winner P, Leonardi D, Mikol D, Lenz R.. PMID 28460892 DOI30083-2)
- Response to erenumab assessed by Headache Impact Test-6 is modulated by genetic factors and arterial hypertension: An explorative cohort study. 2023. European journal of neurology. Zecca C, Terrazzino S, Para D, Campagna G, Viana M, Schankin CJ, Gobbi C.. PMID 36627267 DOI

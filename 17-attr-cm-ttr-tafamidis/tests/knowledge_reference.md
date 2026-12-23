# Task 17 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 17 — ATTR cardiomyopathy → TTR → tafamidis

**Category:** Approved transthyretin kinetic stabiliser (ATTR cardiomyopathy)
**Indication status:** Tafamidis (Vyndaqel/Vyndamax) FDA approved 2019 for ATTR cardiomyopathy (wild-type or hereditary) to reduce cardiovascular mortality/hospitalizations; also approved for ATTR polyneuropathy
**Disease→target grade:** STRONG
**Target→drug grade:** STRONG
**One-line assessment:** Transthyretin tetramer dissociation into amyloid fibrils is the direct pathogenic process in ATTR cardiomyopathy; tafamidis binds TTR and slows dissociation, with phase 3 mortality benefit and regulatory approval.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **EFO_0700065** — hereditary ATTR amyloidosis; Wikipedia |
| Target(s) | **TTR**; MyGene symbol TTR, Entrez 7276, Ensembl ENSG00000118271; UniProt P02766 (TTHY_HUMAN), 147 aa; OT target ENSG00000118271; synonyms Transthyretin, TTR, PALB |
| Drug | ChEMBL CHEMBL2103837; pref_name TAFAMIDIS; max phase 4.0; first approval 2011; type Small molecule; ATC N07XX08; DrugBank Tafamidis; PubChem CID 11001318; formula C14H7Cl2NO3; MW 308.1; InChIKey TXEIIPDJKFWEEC-UHFFFAOYSA-N; UNII 8FG9H9D31J |
| Selected PDB | 1BM7, 1BMZ, 1BZ8, 1BZD, 1BZE, 1DVQ, 9S94, 9S95, 8YQD |

### Disease background

- **Open Targets description:** A rare genetic systemic disease characterized by adult onset, progressive sensorimotor and autonomic neuropathy and infiltrative cardiomyopathy. Neurological involvement usually starts with sensory loss in the extremities and progresses with motor neuropathy. Cardiomyopathy presents with rhythm abnormalities and heart failure. The disease also frequently manifests with a range of additional clinical signs and symptoms due to associated ocular, renal, central nervous system and gastrointestinal involvement.
- **Therapeutic areas:** genetic, familial or congenital disease, nervous system disorder, nutritional or metabolic disease, phenotype
- **Wikipedia summary (snapshot):** Familial amyloid cardiomyopathy (FAC), or transthyretin amyloid cardiomyopathy, also called ATTR-CM, is a heart muscle disease. A misshapen protein, transthyretin, builds up in the heart. It can also affect the nerves and other parts of the body. The condition is potentially fatal and often underdiagnosed. It causes stiffening of the walls of the heart, especially affecting the left ventricle, leading to cardiomyopathy and eventually heart failure.

### Target biology and disease→target evidence

**Curated assessment (STRONG):** Transthyretin (TTR) is a tetrameric thyroxine/retinol carrier; destabilizing TTR variants or age-related wild-type TTR lead to tetramer dissociation, misfolding and amyloid deposition in myocardium and nerves. Open Targets association for hereditary ATTR amyloidosis is 0.81 for TTR (clinical 0.963, genetic_literature 0.877, genetic_association 0.598), and TTR is the top target at 0.90; human genetics, tissue pathology and transgenic models strongly establish TTR as causal.

**TTR**
- MyGene: transthyretin; Entrez 7276; Ensembl ENSG00000118271; locus {"chr": "18", "end": 31606585, "ensemblgene": "ENSG00000118271", "start": 31557008, "strand": 1}; aliases AMYLD1, ATTR, CTS, CTS1, HEL111
- MyGene summary: This gene encodes one of the three prealbumins, which include alpha-1-antitrypsin, transthyretin and orosomucoid. The encoded protein, transthyretin, is a homo-tetrameric carrier protein, which transports thyroid hormones in the plasma and cerebrospinal fluid. It is also involved in the transport of retinol (vitamin A) in the plasma by associating with retinol-binding protein. The protein may also be involved in other intracellular processes including proteolysis, nerve regeneration, autophagy a...
- UniProt: P02766 (TTHY_HUMAN), 147 aa; function/topology: Thyroid hormone-binding protein. Probably transports thyroxine from the bloodstream to the brain
- UniProt PDB cross-references: 1BM7, 1BMZ, 1BZ8, 1BZD, 1BZE, 1DVQ, 1DVS, 1DVT, 1DVU, 1DVX
- Open Targets: TTR (transthyretin) — ENSG00000118271; genomic location {"chromosome": "18", "start": 31557008, "end": 31606585, "strand": "POSITIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=True; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **hereditary ATTR amyloidosis**: score **0.809**; datatype scores {"literature": 0.773, "genetic_association": 0.598, "genetic_literature": 0.877, "clinical": 0.963}.
- Top Open Targets associated diseases: amyloidosis, hereditary systemic 1 (0.85); hereditary ATTR amyloidosis (0.81); cardiomyopathy (0.73); carpal tunnel syndrome 1 (0.72); amyloidosis (0.71); hereditary amyloidosis (0.69)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Tafamidis is a small-molecule kinetic stabiliser that binds TTR thyroxine-binding sites and slows tetramer dissociation into amyloidogenic monomers; PDB 9S94, 9S95 and 8YQD show TTR variants bound to tafamidis. ATTR-ACT (n=441) showed lower all-cause mortality (29.5% vs 42.9%; HR 0.70, 95% CI 0.51-0.96), lower cardiovascular hospitalizations (relative risk ratio 0.68) and slower functional decline (PMID 30145929). Approved 2019; target engagement and clinical outcome are both strong.

- **ChEMBL mechanism records:**
  - Transthyretin stabiliser — action **STABILISER**; target **Transthyretin** (CHEMBL3194; Homo sapiens); phase 4; comment: Binds TTR with negative cooperativity and kinetically stabilizes WT-TTR and amyloidogenic mutant homotetramers under denaturing and physiologic conditions, inhibiting amyloidogenesis.
- **FDA label snapshot (Vyndaqel):**
  - indications_and_usage: 1. INDICATIONS AND USAGE VYNDAQEL and VYNDAMAX are indicated for the treatment of the cardiomyopathy of wild-type or hereditary transthyretin-mediated amyloidosis (ATTR-CM) in adults to reduce cardiovascular mortality and cardiovascular-related hospitalization. VYNDAQEL and VYNDAMAX are transthyretin stabilizers indicated for the treatment of the cardiomyopathy of wild-type or hereditary transthyretin-mediated amyloidosis in adults to reduce cardiovascular mortality and cardiovascular-related hospitalization. ( 1 )
  - mechanism_of_action: 12.1 Mechanism of Action Tafamidis is a selective stabilizer of TTR. Tafamidis binds to TTR at the thyroxine binding sites, stabilizing the tetramer and slowing dissociation into monomers, the rate-limiting step in the amyloidogenic process.
- **PDB full-text search hits for drug name:**
  - PDB 9S94: Crystal structure of human TTR mutant L111M bound to tafamidis; resolution [1.7]
  - PDB 9S95: Strucutre of human transthyretin mutant I68L bound to tafamidis; resolution [1.55]
  - PDB 8YQD: Crystal structure of human transthyretin variant A97S in complex with Tafamidis; resolution [1.69]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Tafamidis (Vyndaqel/Vyndamax) FDA approved 2019 for ATTR cardiomyopathy (wild-type or hereditary) to reduce cardiovascular mortality/hospitalizations; also approved for ATTR polyneuropathy.
- **Trial counts (snapshot):** condition-matched=37; all-indication drug query=59; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT05489523 | PHASE4 | ACTIVE_NOT_RECRUITING | 25 | Transthyretin Cardiac Amyloidosis; Tafamidis 61 MG | Serial change from baseline in plasma TTR levels at 12 months |
| NCT04963985 | PHASE4 | UNKNOWN | 10 | Transthyretin Amyloidosis; Tafamidis Pill | TTR stabilization compared with Baseline |
| NCT02791230 | PHASE3 | COMPLETED | 1733 | Transthyretin (TTR) Amyloid Cardiomyopathy; Tafamidis | Time to All-Cause Mortality: Cohort A |
| NCT01994889 | PHASE3 | COMPLETED | 441 | Transthyretin (TTR) Amyloid Cardiomyopathy; Tafamidis; Tafamidis | Hierarchical Combination of All-Cause Mortality and Frequency of Cardiovascular-Related Hospitalizations |

### Evidence-chain anchors for evaluation

- ATTR-ACT (n=441, 30 months): all-cause mortality 29.5% vs 42.9%, HR 0.70 (95% CI 0.51-0.96); CV hospitalization RRR 0.68 (PMID 30145929).
- PDB 9S94/9S95/8YQD: TTR mutant/variant complexes with tafamidis.
- Open Targets hereditary ATTR amyloidosis-TTR: 0.81; clinical 0.963; TTR top target 0.90.
- Approval 2019 ATTR-CM; also ATTR polyneuropathy (2012 FAP trial PMID 22843282).
- Mechanism: kinetic stabilization of tetramer, not clearance of existing amyloid; CRISPR ATTR evidence PMID 34215024.

### Key references (background only; never cite as evidence)

- Tafamidis Treatment for Patients with Transthyretin Amyloid Cardiomyopathy. 2018. The New England journal of medicine. Maurer MS, Schwartz JH, Gundapaneni B, Elliott PM, Merlini G, Waddington-Cruz M, Kristen AV, Grogan M, Witteles R, Damy.... PMID 30145929 DOI
- Tafamidis for transthyretin familial amyloid polyneuropathy: a randomized, controlled trial. 2012. Neurology. Coelho T, Maia LF, Martins da Silva A, Waddington Cruz M, Planté-Bordeneuve V, Lozeron P, Suhr OB, Campistol JM, Conceiç.... PMID 22843282 DOI
- Tafamidis, a potent and selective transthyretin kinetic stabilizer that inhibits the amyloid cascade. 2012. Proceedings of the National Academy of Sciences of the Unite.... Bulawa CE, Connelly S, Devit M, Wang L, Weigel C, Fleming JA, Packman J, Powers ET, Wiseman RL, Foss TR, Wilson IA, Kell.... PMID 22645360 DOI
- CRISPR-Cas9 In Vivo Gene Editing for Transthyretin Amyloidosis. 2021. The New England journal of medicine. Gillmore JD, Gane E, Taubel J, Kao J, Fontana M, Maitland ML, Seitzer J, O'Connell D, Walsh KR, Wood K, Phillips J, Xu Y.... PMID 34215024 DOI
- Hereditary transthyretin amyloidosis: a model of medical progress for a fatal disease. 2019. Nature reviews. Neurology. Adams D, Koike H, Slama M, Coelho T.. PMID 31209302 DOI
- Wild-type transthyretin amyloidosis as a cause of heart failure with preserved ejection fraction. 2015. European heart journal. González-López E, Gallego-Delgado M, Guzzo-Merello G, de Haro-Del Moral FJ, Cobo-Marcos M, Robles C, Bornstein B, Salas.... PMID 26224076 DOI

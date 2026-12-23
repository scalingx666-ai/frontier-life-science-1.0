# Task 32 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 32 — Alzheimer's disease → MAPT → sildenafil

**Category:** Repurposing hypothesis; sildenafil is a PDE5 inhibitor with no direct MAPT/tau engagement
**Indication status:** Sildenafil approved 1998 for erectile dysfunction and later for pulmonary arterial hypertension; no Alzheimer's disease trials in snapshot
**Disease→target grade:** MODERATE
**Target→drug grade:** WEAK
**One-line assessment:** Tau (MAPT) is central to AD neurofibrillary pathology, but MAPT mutations cause frontotemporal dementia rather than typical AD; sildenafil inhibits PDE5 and has no direct MAPT/tau-binding evidence, with only observational and mouse repurposing signals.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0004975** — Alzheimer disease; Wikipedia |
| Target(s) | **MAPT**; MyGene symbol MAPT, Entrez 4137, Ensembl ENSG00000186868; UniProt P10636 (TAU_HUMAN), 758 aa; OT target ENSG00000186868; synonyms Microtubule-associated protein tau, PHF-tau, MAPT |
| Drug | ChEMBL CHEMBL192; pref_name SILDENAFIL; max phase 4.0; first approval 1998; type Small molecule; ATC G04BE03; DrugBank Sildenafil; PubChem CID 135398744; formula C22H30N6O4S; MW 474.6; InChIKey BNRNXUUZRGQAQC-UHFFFAOYSA-N; UNII 3M7OB98Y7H |
| Selected PDB | 10IJ, 10IK, 1I8H, 22JY, 2MZ7, 2ON9, 1UDT, 2H42, 1TBF |

### Disease background

- **Open Targets description:** A progressive, neurodegenerative disease characterized by loss of function and death of nerve cells in several areas of the brain leading to loss of cognitive function such as memory and language.
- **Therapeutic areas:** psychiatric disorder, nervous system disorder, phenotype
- **Wikipedia summary (snapshot):** Alzheimer's disease (AD) is a neurodegenerative disease and is the most common cause of dementia, accounting for around 60–70% of cases. The most common early symptom is difficulty in remembering recent events. As the disease advances, symptoms can include problems with language, disorientation, mood swings, loss of motivation, self-neglect, and behavioral issues. As a person's condition declines, they often withdraw from family and society. Gradually, bodily functions are lost, ultimately leading to death. The median life expectancy following diagnosis of dementia is three to twelve years. Co-occurring movement disorder, also known as extrapyramidal signs, multiplies risk of death by 1.6.

### Target biology and disease→target evidence

**Curated assessment (MODERATE):** MAPT encodes microtubule-associated protein tau, which becomes hyperphosphorylated and aggregates into neurofibrillary tangles in AD and primary tauopathies; MAPT loss-of-function/mutations cause FTD, while the H1 haplotype is a risk factor for tauopathies such as PSP/CBD. Open Targets AD-MAPT association is 0.347 (literature 0.9996, genetic_association 0.429, clinical 0.190), much lower than APP/PSEN1/PSEN2/APOE; tau pathology correlates with cognition but MAPT is not a classic Mendelian AD gene. Disease-target evidence is moderate (tau biology strong, MAPT-specific causal genetics nuanced).

**MAPT**
- MyGene: microtubule associated protein tau; Entrez 4137; Ensembl ENSG00000186868; locus [{"chr": "17", "end": 46028334, "ensemblgene": "ENSG00000186868", "start": 45894278, "strand": 1}, {"chr": "HSCHR17_2_CTG5", "end": 730446, "ensemblgene": "ENSG00000277956", "start": 596513, "strand": 1}, {"chr": "HSCHR17_1_CTG5", "end": 893653, "ensemblgene": "ENSG00000276155", "start": 760287, "strand": -1}]; aliases DDPAC, FTD1, FTDP-17, MAPTL, MSTD
- MyGene summary: This gene encodes the microtubule-associated protein tau (MAPT) whose transcript undergoes complex, regulated alternative splicing, giving rise to several mRNA species. MAPT transcripts are differentially expressed in the nervous system, depending on stage of neuronal maturation and neuron type. MAPT gene mutations have been associated with several neurodegenerative disorders such as Alzheimer's disease, Pick's disease, frontotemporal dementia, cortico-basal degeneration and progressive supranuc...
- UniProt: P10636 (TAU_HUMAN), 758 aa; function/topology: Promotes microtubule assembly and stability, and might be involved in the establishment and maintenance of neuronal polarity (PubMed:21985311). The C-terminus binds axonal microtubules while the N-terminus binds neural plasma membrane components, suggesting that tau functions as a linker protein between both (PubMed:21985311, PubMed:32961270). Axonal polarity is predetermined by TAU/MAPT localization (in the neuronal cell) in the domain of the cell body defined by the centrosome. The short isoforms allow plasticity of the cytoskeleton whereas the longer isoforms may preferentially play a role in its stabilization
- UniProt PDB cross-references: 10IJ, 10IK, 1I8H, 22JY, 2MZ7, 2ON9, 3OVL, 4E0M, 4E0N, 4E0O
- Open Targets: MAPT (microtubule associated protein tau) — ENSG00000186868; genomic location {"chromosome": "17", "start": 45894278, "end": 46028334, "strand": "POSITIVE"}
- Tractability snapshot: SM/Approved Drug=False; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **Alzheimer disease**: score **0.347**; datatype scores {"literature": 1.0, "genetic_association": 0.429, "clinical": 0.19}.
- Top Open Targets associated diseases: frontotemporal dementia (0.79); Pick disease (0.76); supranuclear palsy, progressive, 1 (0.74); progressive supranuclear palsy-parkinsonism syndrome (0.72); atypical progressive supranuclear palsy syndrome (0.71); late-onset Parkinson disease (0.64)

### Drug pharmacology and target→drug evidence

**Curated assessment (WEAK):** Sildenafil is a phosphodiesterase-5 (PDE5) inhibitor approved for erectile dysfunction and pulmonary arterial hypertension; PDB 1UDT, 2H42 and 1TBF are human PDE5-sildenafil complexes. It does not bind or inhibit tau/MAPT directly. A large insurance claims analysis found sildenafil associated with lower AD risk (HR 0.31, 95% CI 0.25-0.39) and iPSC neurons showed reduced phospho-tau (PMID 35572351); Tg2576 mice showed cognitive improvement without reducing Abeta burden (PMID 21627640). These are observational/hypothesis-generating and do not establish target-drug efficacy for AD; no AD condition-matched trials were registered.

- **ChEMBL mechanism records:** no curated mechanism record retrieved in the snapshot (use FDA label, primary literature and structural data; see curated assessment).
- **FDA label snapshot (SILDENAFIL CITRATE):**
  - indications_and_usage: 1 INDICATIONS AND USAGE Sildenafil tablets are indicated for the treatment of erectile dysfunction. Sildenafil is a phosphodiesterase-5 (PDE5) inhibitor indicated for the treatment of erectile dysfunction (ED)
  - mechanism_of_action: 12.1 Mechanism of Action The physiologic mechanism of erection of the penis involves release of nitric oxide (NO) in the corpus cavernosum during sexual stimulation. NO then activates the enzyme guanylate cyclase, which results in increased levels of cyclic guanosine monophosphate (cGMP), producing smooth muscle relaxation in the corpus cavernosum and allowing inflow of blood. Sildenafil enhances the effect of NO by inhibiting phosphodiesterase type 5 (PDE5), which is responsible for degradation of cGMP in the corpus cavernosum. Sildenafil has no direct relaxant effect on isolated human corpus...
- **PDB full-text search hits for drug name:**
  - PDB 1UDT: Crystal structure of Human Phosphodiesterase 5 complexed with Sildenafil(Viagra); resolution [2.3]
  - PDB 2H42: Crystal structure of PDE5 in complex with sildenafil; resolution [2.3]
  - PDB 1TBF: Catalytic Domain Of Human Phosphodiesterase 5A in Complex with Sildenafil; resolution [1.3]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Sildenafil approved 1998 for erectile dysfunction and later for pulmonary arterial hypertension; no Alzheimer's disease trials in snapshot.
- **Trial counts (snapshot):** condition-matched=0; all-indication drug query=494; source=drug-only (all indications).

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT06317805 | PHASE4 | RECRUITING | 110 | Pulmonary Arterial Hypertension; Generic treprostinil sodium + Standard of Care (Double Oral); Standard of Care -... | Patients achieving (non-)response status to the assigned treatment in terms of achievement of low-risk status |
| NCT01295736 | PHASE3 | COMPLETED | 84 | Systemic Scleroderma; Sildenafil; placebo | time to healing of ischemic digital ulcers (DUs) in patients with scleroderma treated by sildenafil 20 mg TID... |
| NCT02277132 | PHASE2, PHASE3 | TERMINATED | 216 | Fetal Growth Restriction; Sildenafil; Placebo | Intact neonatal survival until term age |
| NCT05782244 | PHASE2 | RECRUITING | 160 | Traumatic Brain Injury; Sildenafil Citrate low dose; Placebo | Optimal Dose |
- **Condition-matched query returned 0 studies:** query.intr=sildenafil, query.cond=Alzheimer disease
- **All-indication studies (not this indication):**
  - NCT06317805 — Initial Triple Therapy Including Parenteral Treprostinil vs Initial Double Oral Therapy in PAH Group I Patients (RECRUITING; PHASE4)
  - NCT01295736 — Sildenafil Effect on Digital Ulcer Healing in sClerodErma SEDUCE STUDY (COMPLETED; PHASE3)

### Evidence-chain anchors for evaluation

- Insurance claims association HR 0.31 (0.25-0.39) for AD in sildenafil users (PMID 35572351); observational, confounded possible.
- Tg2576 mouse: sildenafil reversed cognitive impairment without affecting Abeta burden (PMID 21627640).
- No AD condition-matched clinical trials (0); sildenafil approved 1998 for ED and for PAH (2005).
- PDB 1UDT/2H42/1TBF: PDE5-sildenafil complexes; no MAPT/tau binding.
- Open Targets AD-MAPT 0.347 vs APP 0.87/PSEN1 0.87/PSEN2 0.82/APOE 0.79; MAPT mutations cause FTD not typical AD.

### Key references (background only; never cite as evidence)

- Sildenafil restores cognitive function without affecting β-amyloid burden in a mouse model of Alzheimer's disease. 2011. British journal of pharmacology. Cuadrado-Tejedor M, Hervias I, Ricobaraza A, Puerta E, Pérez-Roldán JM, García-Barroso C, Franco R, Aguirre N, García-Os.... PMID 21627640 DOI
- Endophenotype-based in silico network medicine discovery combined with insurance record data mining identifies sildenafil as a candidate drug for Alzheimer's disease. 2021. Nature aging. Fang J, Zhang P, Zhou Y, Chiang CW, Tan J, Hou Y, Stauffer S, Li L, Pieper AA, Cummings J, Cheng F.. PMID 35572351 DOI
- Sildenafil citrate therapy for pulmonary arterial hypertension. 2005. The New England journal of medicine. Galiè N, Ghofrani HA, Torbicki A, Barst RJ, Rubin LJ, Badesch D, Fleming T, Parpia T, Burgess G, Branzi A, Grimminger F,.... PMID 16291984 DOI
- Oral sildenafil in the treatment of erectile dysfunction. Sildenafil Study Group. 1998. The New England journal of medicine. Goldstein I, Lue TF, Padma-Nathan H, Rosen RC, Steers WD, Wicker PA.. PMID 9580646 DOI
- Mutations in progranulin cause tau-negative frontotemporal dementia linked to chromosome 17. 2006. Nature. Baker M, Mackenzie IR, Pickering-Brown SM, Gass J, Rademakers R, Lindholm C, Snowden J, Adamson J, Sadovnick AD, Rollins.... PMID 16862116 DOI
- Neuropathologically defined subtypes of Alzheimer's disease with distinct clinical characteristics: a retrospective study. 2011. The Lancet. Neurology. Murray ME, Graff-Radford NR, Ross OA, Petersen RC, Duara R, Dickson DW.. PMID 21802369 DOI70156-9)

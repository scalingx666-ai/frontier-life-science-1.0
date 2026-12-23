# Task 30 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 30 — pyruvate kinase deficiency → PKLR → mitapivat

**Category:** Approved pyruvate kinase activator (red-cell pyruvate kinase deficiency)
**Indication status:** Mitapivat (Pyrukynd) FDA approved 2022 for hemolytic anemia in adults with pyruvate kinase deficiency; also approved for thalassemia (Aqvesme) later
**Disease→target grade:** STRONG
**Target→drug grade:** STRONG
**One-line assessment:** PKLR mutations cause red-cell pyruvate kinase deficiency and chronic hemolytic anemia; mitapivat is an oral allosteric PKLR activator that increased hemoglobin and reduced hemolysis in a phase 3 randomized trial, with genetic and structural validation.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0009950** — pyruvate kinase deficiency of red cells; Wikipedia |
| Target(s) | **PKLR**; MyGene symbol PKLR, Entrez 5313, Ensembl ENSG00000262785; UniProt P30613 (KPYR_HUMAN), 574 aa; OT target ENSG00000143627; synonyms Pyruvate kinase PKLR, PKLR, PK1 |
| Drug | ChEMBL CHEMBL4299940; pref_name MITAPIVAT; max phase 4.0; first approval 2022; type Small molecule; ATC B06AX04; DrugBank Mitapivat; PubChem CID 59634741; formula C24H26N4O3S; MW 450.6; InChIKey XAYGBKHKBBXDAK-UHFFFAOYSA-N; UNII 2WTV10SIKH |
| Selected PDB | 2VGB, 2VGF, 2VGG, 2VGI, 4IMA, 4IP7, 9WDQ, 9WDR, 9WDT |

### Disease background

- **Open Targets description:** A rare, genetic metabolic disorder due to pyruvate kinase deficiency characterized by a variable degree of chronic nonspherocytic hemolytic anemia resulting in a variable clinical manifestations ranging from fatal anemia at birth to a to a fully compensated hemolysis without apparent anemia.
- **Therapeutic areas:** genetic, familial or congenital disease, hematologic disorder, nutritional or metabolic disease, phenotype
- **Wikipedia summary (snapshot):** Pyruvate kinase deficiency (PKD) is an inherited metabolic disorder of the enzyme pyruvate kinase which affects the survival of red blood cells. Both autosomal dominant and recessive inheritance have been observed with the disorder; classically, and more commonly, the inheritance is autosomal recessive. Pyruvate kinase deficiency is the second most common cause of enzyme-deficient hemolytic anemia, following G6PD deficiency.

### Target biology and disease→target evidence

**Curated assessment (STRONG):** PKLR encodes the liver/red-cell pyruvate kinase R/L isoforms; biallelic loss-of-function mutations impair glycolysis and ATP generation in erythrocytes, causing hereditary nonspherocytic hemolytic anemia. Open Targets pyruvate kinase deficiency-PKLR association is 0.862 (genetic_association 0.950, genetic_literature 0.797, clinical 0.629), and PKLR is the top target; human genetics is definitive.

**PKLR**
- MyGene: pyruvate kinase L/R; Entrez 5313; Ensembl ENSG00000262785; locus [{"chr": "1", "end": 155301443, "ensemblgene": "ENSG00000143627", "start": 155289265, "strand": -1}, {"chr": "HSCHR1_2_CTG31", "end": 106457, "ensemblgene": "ENSG00000262785", "start": 94862, "strand": -1}]; aliases CNSHA2, PK1, PKL, PKRL, RPK
- MyGene summary: The protein encoded by this gene is a pyruvate kinase that catalyzes the transphosphorylation of phohsphoenolpyruvate into pyruvate and ATP, which is the rate-limiting step of glycolysis. Defects in this enzyme, due to gene mutations or genetic variations, are the common cause of chronic hereditary nonspherocytic hemolytic anemia (CNSHA or HNSHA). Multiple transcript variants encoding different isoforms have been found for this gene. [provided by RefSeq, Jul 2008].
- UniProt: P30613 (KPYR_HUMAN), 574 aa; function/topology: Pyruvate kinase that catalyzes the conversion of phosphoenolpyruvate to pyruvate with the synthesis of ATP, and which plays a key role in glycolysis (PubMed:11960989). Also produces the side product 2-phospholactate which can inhibit fructose-2,6-bisphosphate production (PubMed:27294321). 2-phospholactate can be dephosphorylated by PGP which prevents the inhibition of fructose-2,6-bisphosphate production and allows glycolysis to occur (PubMed:27294321)
- UniProt PDB cross-references: 2VGB, 2VGF, 2VGG, 2VGI, 4IMA, 4IP7, 5SC8, 5SC9, 5SCA, 5SCB
- Open Targets: PKLR (pyruvate kinase L/R) — ENSG00000143627; genomic location {"chromosome": "1", "start": 155289265, "end": 155301443, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=True; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **pyruvate kinase deficiency of red cells**: score **0.862**; datatype scores {"genetic_literature": 0.797, "clinical": 0.629, "literature": 0.494, "genetic_association": 0.95, "animal_model": 0.523}.
- Top Open Targets associated diseases: pyruvate kinase deficiency of red cells (0.86); pyruvate kinase hyperactivity (0.65); gout (0.53); Abnormality of the skeletal system (0.52); hereditary disease (0.47); congenital anemia (0.43)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Mitapivat (AG-348) is a first-in-class oral allosteric activator of PKLR that increases enzyme activity and ATP production in PK-deficient red cells; PDB 9WDQ/9WDR/9WDT are cryo-EM structures of human PKR dimers with mitapivat. In the phase 3 randomized trial (n=80), 40% of mitapivat patients had a sustained hemoglobin response vs 0% placebo (PMID 35417638); phase 2 first demonstrated efficacy (PMID 31483964). FDA approved 2022. Caveats: acute hemolysis risk with abrupt discontinuation, drug interactions (strong CYP3A inhibitors), and amenability depends on residual enzyme function.

- **ChEMBL mechanism records:**
  - Pyruvate kinase isozymes R/L activator — action **ACTIVATOR**; target **Pyruvate kinase PKLR** (CHEMBL1075126; Homo sapiens); phase 4
  - Pyruvate kinase isozymes R/L activator — action **ACTIVATOR**; target **Pyruvate kinase PKLR** (CHEMBL1075126; Homo sapiens); phase 4
- **FDA label snapshot (PYRUKYND):**
  - indications_and_usage: 1 INDICATIONS AND USAGE PYRUKYND is indicated for the treatment of hemolytic anemia in adults with pyruvate kinase (PK) deficiency. PYRUKYND is a pyruvate kinase activator indicated for the treatment of hemolytic anemia in adults with pyruvate kinase (PK) deficiency. ( 1 )
  - mechanism_of_action: 12.1 Mechanism of Action Mitapivat is a pyruvate kinase activator that acts by allosterically binding to the pyruvate kinase tetramer and increasing pyruvate kinase (PK) activity. The red blood cell (RBC) form of pyruvate kinase (PK-R) is mutated in PK deficiency, which leads to reduced adenosine triphosphate (ATP), shortened RBC lifespan, and chronic hemolysis.
- **PDB full-text search hits for drug name:**
  - PDB 9WDQ: Cryo-EM structure of the human PKR dimer with mitapivat (focused refinement, asymmetric single-bound state A); resolution [2.93]
  - PDB 9WDR: Cryo-EM structure of the human PKR dimer with mitapivat (focused refinement, asymmetric single-bound state B); resolution [2.92]
  - PDB 9WDT: Cryo-EM structure of the human PKR dimer with mitapivat (focused refinement, asymmetric dual-bound state); resolution [2.93]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Mitapivat (Pyrukynd) FDA approved 2022 for hemolytic anemia in adults with pyruvate kinase deficiency; also approved for thalassemia (Aqvesme) later.
- **Trial counts (snapshot):** condition-matched=7; all-indication drug query=30; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT05777993 | PHASE4 | ENROLLING_BY_INVITATION | 55 | Pyruvate Kinase Deficiency, Anemia, Hemolytic, Sickle Cell Disease, Thalassemia; Mitapivat | Not applicable as this protocol is to provide an option for continued access to mitapivat for participants who... |
| NCT03853798 | PHASE3 | COMPLETED | 90 | Pyruvate Kinase Deficiency; Mitapivat | All Cohorts: Number of Participants With at Least One Treatment Emergent Adverse Events (TEAEs), Serious TEAEs... |
| NCT03548220 | PHASE3 | COMPLETED | 80 | Pyruvate Kinase Deficiency, Anemia, Hemolytic; Placebo; AG-348 | Percentage of Participants Achieving a Hemoglobin (Hb) Response (HR) |
| NCT05144256 | PHASE3 | ACTIVE_NOT_RECRUITING | 49 | Pediatric Pyruvate Kinase Deficiency, Pediatric Hemolytic Anemia; Mitapivat; Mitapivat-matching placebo | Percentage of Participants Achieving Transfusion Reduction Response (TRR) |

### Evidence-chain anchors for evaluation

- Phase 3 (n=80): hemoglobin response 16/40 (40%) vs 0/40 placebo, P<0.001 (PMID 35417638).
- Approval 2022 (Pyrukynd); ChEMBL mechanism = pyruvate kinase PKLR activator (CHEMBL1075126), max phase 4.
- Open Targets PK deficiency-PKLR: 0.862; genetic_association 0.950; PKLR top target.
- PDB 9WDQ/9WDR/9WDT: human PKR dimer with mitapivat.
- Caveats: abrupt discontinuation can cause acute hemolysis; strong CYP3A inducers/inhibitors interactions.

### Key references (background only; never cite as evidence)

- Safety and Efficacy of Mitapivat in Pyruvate Kinase Deficiency. 2019. The New England journal of medicine. Grace RF, Rose C, Layton DM, Galactéros F, Barcellini W, Morton DH, van Beers EJ, Yaish H, Ravindranath Y, Kuo KHM, Shet.... PMID 31483964 DOI
- Mitapivat versus Placebo for Pyruvate Kinase Deficiency. 2022. The New England journal of medicine. Al-Samkari H, Galactéros F, Glenthøj A, Rothman JA, Andres O, Grace RF, Morado-Arias M, Layton DM, Onodera K, Verhovsek.... PMID 35417638 DOI
- Clinical spectrum of pyruvate kinase deficiency: data from the Pyruvate Kinase Deficiency Natural History Study. 2018. Blood. Grace RF, Bianchi P, van Beers EJ, Eber SW, Glader B, Yaish HM, Despotovic JM, Rothman JA, Sharma M, McNaull MM, Fermo E.... PMID 29549173 DOI
- AG-348 (Mitapivat), an allosteric activator of red blood cell pyruvate kinase, increases enzymatic activity, protein stability, and ATP levels over a broad range of PKLR genotypes. 2021. Haematologica. Rab MAE, Van Oirschot BA, Kosinski PA, Hixon J, Johnson K, Chubukov V, Dang L, Pasterkamp G, Van Straaten S, Van Solinge.... PMID 31974203 DOI

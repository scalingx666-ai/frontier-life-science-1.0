# Task 23 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 23 — hypertension → CACNA1C → nifedipine

**Category:** Approved L-type calcium channel blocker (hypertension)
**Indication status:** Nifedipine approved 1981; extended-release formulations for hypertension and vasospastic/stable angina
**Disease→target grade:** STRONG
**Target→drug grade:** STRONG
**One-line assessment:** CACNA1C encodes the pore-forming subunit of the vascular smooth-muscle L-type calcium channel; nifedipine blocks these channels to cause vasodilation and lower blood pressure, with strong genetic and clinical support.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0005044** — hypertensive disorder; Wikipedia |
| Target(s) | **CACNA1C**; MyGene symbol CACNA1C, Entrez 775, Ensembl ENSG00000285479; UniProt Q13936 (CAC1C_HUMAN), 2221 aa; OT target ENSG00000151067; synonyms Voltage-dependent L-type calcium channel subunit alpha-1C, CACNA1C, CACH2 |
| Drug | ChEMBL CHEMBL193; pref_name NIFEDIPINE; max phase 4.0; first approval 1981; type Small molecule; ATC C08CA05, C08CA55; DrugBank Nifedipine; PubChem CID 4485; formula C17H18N2O6; MW 346.3; InChIKey HYIMSNHJOBLJNT-UHFFFAOYSA-N; UNII I9ZF7L6G2L |
| Selected PDB | 1T0J, 2BE6, 2F3Y, 2F3Z, 2LQC, 3G43, 6JP5, 6JPB, 6JP8 |

### Disease background

- **Open Targets description:** Persistently high systemic arterial blood pressure. Based on multiple readings (blood pressure determination), hypertension is currently defined as when systolic pressure is consistently greater than 140 mm Hg or when diastolic pressure is consistently 90 mm Hg or more.
- **Therapeutic areas:** cardiovascular disorder, phenotype
- **Wikipedia summary (snapshot):** Hypertension, also known as high blood pressure, is a long-term medical condition in which the blood pressure in the arteries is persistently elevated. High blood pressure usually does not cause symptoms itself. It is, however, a major risk factor for stroke, coronary artery disease, heart failure, atrial fibrillation, peripheral arterial disease, vision loss, chronic kidney disease, and dementia. Hypertension is a major cause of premature death worldwide.

### Target biology and disease→target evidence

**Curated assessment (STRONG):** CACNA1C (Cav1.2) mediates calcium influx into vascular smooth muscle and cardiac myocytes; L-type channel blockade causes arterial vasodilation and reduced blood pressure. Open Targets hypertensive disorder-CACNA1C association is 0.71 (genetic_association 0.633, clinical 0.999); CACNA1C is one of the best-replicated blood-pressure GWAS loci and a known Mendelian channelopathy gene (Timothy syndrome/Long QT). Disease-target evidence is strong, with the caveat that essential hypertension is polygenic and heterogeneous.

**CACNA1C**
- MyGene: calcium voltage-gated channel subunit alpha1 C; Entrez 775; Ensembl ENSG00000285479; locus [{"chr": "12", "end": 2697950, "ensemblgene": "ENSG00000151067", "start": 1970690, "strand": 1}, {"chr": "HG1815_PATCH", "end": 1046066, "ensemblgene": "ENSG00000285479", "start": 312916, "strand": 1}]; aliases CACH2, CACN2, CACNA1C-IT2, CACNL1A1, CCHL1A1
- MyGene summary: This gene encodes an alpha-1 subunit of a voltage-dependent calcium channel. Calcium channels mediate the influx of calcium ions into the cell upon membrane polarization. The alpha-1 subunit consists of 24 transmembrane segments and forms the pore through which ions pass into the cell. The calcium channel consists of a complex of alpha-1, alpha-2/delta, beta, and gamma subunits in a 1:1:1:1 ratio. There are multiple isoforms of each of these proteins, either encoded by different genes or the res...
- UniProt: Q13936 (CAC1C_HUMAN), 2221 aa; function/topology: Pore-forming, alpha-1C subunit of the voltage-gated calcium channel that gives rise to L-type calcium currents (PubMed:12181424, PubMed:15454078, PubMed:15863612, PubMed:16299511, PubMed:17224476, PubMed:20953164, PubMed:23677916, PubMed:24728418, PubMed:26253506, PubMed:27218670, PubMed:29078335, PubMed:29742403, PubMed:30023270, PubMed:30172029, PubMed:34163037, PubMed:8099908). Mediates influx of calcium ions into the cytoplasm, and thereby triggers calcium release from the sarcoplasm (By similarity). Plays an important role in excitation-contraction coupling in the heart. Required for normal heart development and normal regulation of heart rhythm (PubMed:15454078, PubMed:15863612, PubMed:17224476, PubMed:24728418, PubMed:26253506). Required for normal contraction of smooth muscle cells in blood vessels and in the intestine. Essential for normal blood pressure regulation via its role...
- UniProt PDB cross-references: 1T0J, 2BE6, 2F3Y, 2F3Z, 2LQC, 3G43, 3OXQ, 5V2P, 5V2Q, 6C0A
- Open Targets: CACNA1C (calcium voltage-gated channel subunit alpha1 C) — ENSG00000151067; genomic location {"chromosome": "12", "start": 1970690, "end": 2697950, "strand": "POSITIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **hypertensive disorder**: score **0.710**; datatype scores {"literature": 0.498, "genetic_association": 0.633, "clinical": 0.999}.
- Top Open Targets associated diseases: Timothy syndrome (0.82); long QT syndrome 8 (0.72); Brugada syndrome 3 (0.72); hypertensive disorder (0.71); neurodevelopmental disorder with hypotonia, language delay, and skeletal defects with or without seizures (0.70); CACNA1C-related disorder (0.69)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Nifedipine is a dihydropyridine L-type calcium-channel blocker binding the alpha-1C subunit; PDB 6JP5 is a rabbit Cav1.1-nifedipine complex illustrating the dihydropyridine binding site. Approved 1981; long-acting/extended-release nifedipine is effective for hypertension and angina. Safety notes include reflex tachycardia, peripheral edema, flushing/headache and CYP3A4/grapefruit interactions; immediate-release short-acting nifedipine is avoided in acute coronary syndromes. Target-drug evidence is strong.

- **ChEMBL mechanism records:**
  - Voltage-gated L-type calcium channel blocker — action **BLOCKER**; target **Voltage-gated L-type calcium channel** (CHEMBL2095229; Homo sapiens); phase 4
- **FDA label snapshot (Nifedipine):**
  - indications_and_usage: INDICATIONS & USAGE I. Vasospastic Angina Nifedipine extended-release tablets are indicated for the management of vasospastic angina confirmed by any of the following criteria: 1) classical pattern of angina at rest accompanied by ST segment elevation, 2) angina or coronary artery spasm provoked by ergonovine, or 3) angiographically demonstrated coronary artery spasm. In those patients who have had angiography, the presence of significant fixed obstructive disease is not incompatible with the diagnosis of vasospastic angina, provided that the above criteria are satisfied. Nifedipine extended-r...
- **PDB full-text search hits for drug name:**
  - PDB 6JP5: Rabbit Cav1.1-Nifedipine Complex; resolution [2.9]
  - PDB 6JPB: Rabbit Cav1.1-Diltiazem Complex; resolution [2.9]
  - PDB 6JP8: Rabbit Cav1.1-Bay K8644 Complex; resolution [2.7]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Nifedipine approved 1981; extended-release formulations for hypertension and vasospastic/stable angina.
- **Trial counts (snapshot):** condition-matched=92; all-indication drug query=198; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT04330300 | PHASE4 | SUSPENDED | 2414 | Hypertension, COVID-19; Thiazide or Thiazide-like diuretics; Calcium Channel Blockers | Number of Covid-19 positive participants who die, require intubation in ICU, or require hospitalization for no... |
| NCT00993109 | PHASE4 | COMPLETED | 360 | Hypertension; Adalat (Nifedipine, BAYA1040); Diovan (Valsartan) | Mean Systolic BP and Diastolic BP on office Blood Pressure monitoring |
| NCT04790279 | PHASE4 | COMPLETED | 175 | Hypertension in Pregnancy; Amlodipine; NIFEdipine ER | Length of Stay |
| NCT02940548 | PHASE4 | TERMINATED | 99 | Hypertension; Nifedipine GITS; Amlodipine besylate | Nighttime systolic blood pressure reduction |

### Evidence-chain anchors for evaluation

- Approval 1981; ChEMBL CHEMBL193 max phase 4; mechanism = voltage-gated L-type calcium channel blocker.
- PDB 6JP5: rabbit Cav1.1-nifedipine complex.
- Open Targets hypertensive disorder-CACNA1C: 0.71 (genetic 0.633, clinical 0.999).
- Key outcome trial: long-acting calcium-channel blocker morbidity/mortality PMID 10972368; dose-related mortality signal with short-acting nifedipine PMID 7648682.
- CYP3A4/grapefruit interaction PMID 1671113; pharmacogenomic/BP association PMID 21444836.

### Key references (background only; never cite as evidence)

- Morbidity and mortality in patients randomised to double-blind treatment with a long-acting calcium-channel blocker or diuretic in the International Nifedipine GITS study: Intervention as a Goal in Hy. 2000. Lancet (London, England). Brown MJ, Palmer CR, Castaigne A, de Leeuw PW, Mancia G, Rosenthal T, Ruilope LM.. PMID 10972368 DOI02527-7)
- Nifedipine. Dose-related increase in mortality in patients with coronary heart disease. 1995. Circulation. Furberg CD, Psaty BM, Meyer JV.. PMID 7648682 DOI
- Association of hypertension drug target genes with blood pressure and hypertension in 86,588 individuals. 2011. Hypertension (Dallas, Tex. : 1979). Johnson AD, Newton-Cheh C, Chasman DI, Ehret GB, Johnson T, Rose L, Rice K, Verwoert GC, Launer LJ, Gudnason V, Larson M.... PMID 21444836 DOI
- Interaction of citrus juices with felodipine and nifedipine. 1991. Lancet (London, England). Bailey DG, Spence JD, Munoz C, Arnold JM.. PMID 1671113 DOI90872-m)

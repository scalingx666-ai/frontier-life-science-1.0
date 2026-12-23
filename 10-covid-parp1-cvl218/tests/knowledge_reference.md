# Task 10 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 10 — COVID-19 → PARP1 → CVL218

**Category:** AI/integrative repurposing hypothesis: PARP1 inhibitor CVL218 for COVID-19
**Indication status:** CVL218 (mefuparib) is an investigational PARP1/2 inhibitor in phase 1/2 solid-tumor trial NCT06078670; no COVID-19 trials in snapshot
**Disease→target grade:** WEAK
**Target→drug grade:** MODERATE
**One-line assessment:** PARP1 is a plausible mediator of hyperinflammation and DNA damage in severe COVID-19 but lacks human causal evidence; CVL218 directly inhibits PARP1/2 and has in vitro SARS-CoV-2 activity, yet no COVID-19 clinical data exist.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0100096** — COVID-19; Wikipedia |
| Target(s) | **PARP1**; MyGene symbol PARP1, Entrez 142, Ensembl ENSG00000143799; UniProt P09874 (PARP1_HUMAN), 1014 aa; OT target ENSG00000143799; synonyms Poly [ADP-ribose] polymerase 1, Poly [ADP-ribose] polymerase 1, processed C-terminus, Poly [ADP-ribose] polymerase 1, processed N-terminus |
| Drug | PubChem CID 71488522; formula C17H15FN2O2; MW 298.31; InChIKey ROBJKLPZIPNAMV-UHFFFAOYSA-N |
| Selected PDB | 1UK0, 1UK1, 1WOK, 2COK, 2CR9, 2CS2 |

### Disease background

- **Open Targets description:** A disease caused by infection with severe acute respiratory syndrome coronavirus 2.
- **Therapeutic areas:** infectious disease
- **Wikipedia summary (snapshot):** Coronavirus disease 2019 (COVID-19) is a contagious disease caused by the coronavirus SARS-CoV-2. Starting in January 2020, the disease spread worldwide, resulting in the COVID-19 pandemic. Since then, it has continued to circulate globally, causing repeated waves of infection.

### Target biology and disease→target evidence

**Curated assessment (WEAK):** PARP1 is a nuclear DNA-repair enzyme that becomes activated by oxidative/nitrosative stress and contributes to inflammatory cell death and cytokine production; PARP inhibition has been proposed for acute lung injury and COVID-19 hyperinflammation (PMID 32640172, 33895786). Open Targets COVID-19 top targets are TYK2 0.69, ACE2 0.68, IFNAR2 0.65, IL10RB 0.61, TMPRSS2 0.60; PARP1 is not a top association and no human genetic causal evidence was found. Disease-target evidence is weak/mechanistic.

**PARP1**
- MyGene: poly(ADP-ribose) polymerase 1; Entrez 142; Ensembl ENSG00000143799; locus {"chr": "1", "end": 226408154, "ensemblgene": "ENSG00000143799", "start": 226360210, "strand": -1}; aliases ADPRT, ADPRT 1, ADPRT1, ARTD1, PARP
- MyGene summary: This gene encodes a chromatin-associated enzyme, poly(ADP-ribosyl)transferase, which modifies various nuclear proteins by poly(ADP-ribosyl)ation. The modification is dependent on DNA and is involved in the regulation of various important cellular processes such as differentiation, proliferation, and tumor transformation and also in the regulation of the molecular events involved in the recovery of cell from DNA damage. In addition, this enzyme may be the site of mutation in Fanconi anemia, and m...
- UniProt: P09874 (PARP1_HUMAN), 1014 aa; function/topology: Poly-ADP-ribosyltransferase that mediates poly-ADP-ribosylation of proteins and plays a key role in DNA repair (PubMed:17177976, PubMed:18055453, PubMed:18172500, PubMed:19344625, PubMed:19661379, PubMed:20388712, PubMed:21680843, PubMed:22582261, PubMed:23230272, PubMed:25043379, PubMed:26344098, PubMed:26626479, PubMed:26626480, PubMed:30104678, PubMed:31796734, PubMed:32028527, PubMed:32241924, PubMed:32358582, PubMed:33186521, PubMed:34465625, PubMed:34737271, PubMed:40913147). Mediates glutamate, aspartate, serine, threonine, histidine or tyrosine ADP-ribosylation of proteins: the ADP-D-ribosyl group of NAD(+) is transferred to the acceptor carboxyl group of target residues and further ADP-ribosyl groups are transferred to the 2'-position of the terminal adenosine moiety, building up a polymer with an average chain length of 20-30 units (PubMed:19764761, PubMed:25043379, PubMed:2819...
- UniProt PDB cross-references: 1UK0, 1UK1, 1WOK, 2COK, 2CR9, 2CS2, 2DMJ, 2JVN, 2L30, 2L31
- Open Targets: PARP1 (poly(ADP-ribose) polymerase 1) — ENSG00000143799; genomic location {"chromosome": "1", "start": 226360210, "end": 226408154, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=True; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **COVID-19**: not in the top 30 target-associated diseases for this target in the snapshot.
- Top Open Targets associated diseases: ovarian cancer (0.62); neoplasm (0.59); breast cancer (0.58); ovarian carcinoma (0.57); fallopian tube cancer (0.56); prostate cancer (0.54)

### Drug pharmacology and target→drug evidence

**Curated assessment (MODERATE):** CVL218 (mefuparib) is an oral PARP1/2 inhibitor in phase 1/2 development for advanced solid tumors (NCT06078670); its ADME and phase I oncology data are reported (PMID 36283983, 40636285). An integrative drug-repositioning study found CVL218 inhibits SARS-CoV-2 replication in vitro without obvious cytopathic effect, interacts with viral nucleocapsid protein and suppresses LPS-induced inflammatory cytokines (PMID 33895786). ChEMBL has no curated mechanism record; direct PARP1/2 inhibition is established in oncology, but COVID-19 efficacy is entirely preclinical.

- **ChEMBL mechanism records:** no curated mechanism record retrieved in the snapshot (use FDA label, primary literature and structural data; see curated assessment).
- **FDA label snapshot:** no approved drug label retrieved (investigational/not FDA-approved for this indication, or no exact match).

### Clinical trials and approval snapshot

- **Approval/regulatory status:** CVL218 (mefuparib) is an investigational PARP1/2 inhibitor in phase 1/2 solid-tumor trial NCT06078670; no COVID-19 trials in snapshot.
- **Trial counts (snapshot):** condition-matched=0; all-indication drug query=1; source=drug-only (all indications).

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT06078670 | PHASE1, PHASE2 | UNKNOWN | 96 | Advanced Solid Tumor; CVL218 | Incidence of dose-limiting toxicity (DLT) during the observation period of DLT |
- **Condition-matched query returned 0 studies:** query.intr=CVL218, query.cond=COVID-19
- **All-indication studies (not this indication):**
  - NCT06078670 — PARP Inhibitor CVL218 in Combination Therapy for Patients With Advanced Solid Tumors (UNKNOWN; PHASE1, PHASE2)

### Evidence-chain anchors for evaluation

- NCT06078670: phase 1/2, n=96, advanced solid tumors (not COVID-19).
- Open Targets COVID-19 top targets TYK2 0.69, ACE2 0.68, IFNAR2 0.65, IL10RB 0.61, TMPRSS2 0.60; PARP1 not top.
- CVL218 in vitro SARS-CoV-2 inhibition and N-protein interaction (PMID 33895786); no COVID-19 trial.
- CVL218 ADME (PMID 36283983) and phase I solid-tumor trial (PMID 40636285).
- Report should not conflate PARP1 oncology mechanism with COVID-19 clinical evidence.

### Key references (background only; never cite as evidence)

- An integrative drug repositioning framework discovered a potential therapeutic agent targeting COVID-19. 2021. Signal transduction and targeted therapy. Ge Y, Tian T, Huang S, Wan F, Li J, Li S, Wang X, Yang H, Hong L, Wu N, Yuan E, Luo Y, Cheng L, Hu C, Lei Y, Shu H, Feng.... PMID 33895786 DOI
- Absorption, distribution, metabolism, and excretion of [<sup>14</sup>C]Mefuparib (CVL218), a novel PARP1/2 inhibitor, in rats. 2022. Cancer chemotherapy and pharmacology. Li XM, Zheng YD, Zhang YF, Huan XJ, Yang C, Liu ML, Shen XK, Yang CH, Diao XX.. PMID 36283983 DOI
- Phase I Clinical Trial of CVL218, a Novel PARP1/2 Inhibitor, in Patients with Advanced Solid Tumors. 2025. MedComm. Chen Z, Chen G, Ma Y, Zhao H, Zhan J, Huang Y, Yang Y, Zhao Y, Hong S, Zhou T, Fang W, Zhang L, Zhang Y.. PMID 40636285 DOI
- Poly(ADP-Ribose) Polymerase Inhibition in Acute Lung Injury. A Reemerging Concept. 2020. American journal of respiratory cell and molecular biology. Szabo C, Martins V, Liaudet L.. PMID 32640172 DOI

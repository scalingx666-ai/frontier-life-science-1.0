# Task 14 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 14 — HER2-overexpressing breast cancer → ERBB2 → trastuzumab

**Category:** Approved anti-HER2 monoclonal antibody (HER2-overexpressing breast cancer)
**Indication status:** Trastuzumab (Herceptin) FDA approved 1998 for HER2-overexpressing breast cancer (adjuvant/metastatic); also HER2-positive gastric/GEJ adenocarcinoma
**Disease→target grade:** STRONG
**Target→drug grade:** STRONG
**One-line assessment:** ERBB2 (HER2) amplification/overexpression is an oncogenic driver and validated biomarker in about 15-20% of breast cancers; trastuzumab binds ERBB2 and improves survival across adjuvant and metastatic settings.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0006244** — HER2 positive breast carcinoma; Wikipedia |
| Target(s) | **ERBB2**; MyGene symbol ERBB2, Entrez 2064, Ensembl ENSG00000141736; UniProt P04626 (ERBB2_HUMAN), 1255 aa; OT target ENSG00000141736; synonyms Receptor tyrosine-protein kinase erbB-2, MLN 19, CD340 |
| Drug | ChEMBL CHEMBL1201585; pref_name TRASTUZUMAB; max phase 4.0; first approval 1998; type Antibody; ATC L01FD01 |
| Selected PDB | 1MFG, 1MFL, 1MW4, 1N8Z, 1QR1, 1S78, 9N8Q, 9YZZ, 7PKL |

### Disease background

- **Open Targets description:** A biologic subset of breast carcinoma defined by high expression of HER2, GRB7, and TRAP100, and by lack of expression of estrogen receptor (ER).
- **Therapeutic areas:** reproductive system or breast disease, cancer or benign tumor
- **Wikipedia summary (snapshot):** Receptor tyrosine-protein kinase erbB-2 is a protein that normally resides in the membranes of cells and is encoded by the ERBB2 gene. ERBB is abbreviated from erythroblastic oncogene B, a gene originally isolated from the avian genome. The human protein is also frequently referred to as HER2 or CD340.

### Target biology and disease→target evidence

**Curated assessment (STRONG):** ERBB2 encodes the HER2 receptor tyrosine kinase; amplification/overexpression occurs in approximately 15-20% of breast cancers and drives proliferation through HER2/HER3-PI3K-MAPK signaling. Open Targets HER2-positive breast carcinoma shows ERBB2 as the top target (0.62, clinical 0.907, somatic mutation 0.456); ERBB2 testing by IHC/ISH is standard of care. Human tumor genetics, functional studies, and clinical biomarker-defined trials give strong disease-target evidence.

**ERBB2**
- MyGene: erb-b2 receptor tyrosine kinase 2; Entrez 2064; Ensembl ENSG00000141736; locus {"chr": "17", "end": 39730426, "ensemblgene": "ENSG00000141736", "start": 39687914, "strand": 1}; aliases CD340, HER-2, HER-2/neu, HER2, MLN 19
- MyGene summary: This gene encodes a member of the epidermal growth factor (EGF) receptor family of receptor tyrosine kinases. This protein has no ligand binding domain of its own and therefore cannot bind growth factors. However, it does bind tightly to other ligand-bound EGF receptor family members to form a heterodimer, stabilizing ligand binding and enhancing kinase-mediated activation of downstream signalling pathways, such as those involving mitogen-activated protein kinase and phosphatidylinositol-3 kinas...
- UniProt: P04626 (ERBB2_HUMAN), 1255 aa; function/topology: Protein tyrosine kinase that is part of several cell surface receptor complexes, but that apparently needs a coreceptor for ligand binding. Essential component of a neuregulin-receptor complex, although neuregulins do not interact with it alone. GP30 is a potential ligand for this receptor. Regulates outgrowth and stabilization of peripheral microtubules (MTs). Upon ERBB2 activation, the MEMO1-RHOA-DIAPH1 signaling pathway elicits the phosphorylation and thus the inhibition of GSK3B at cell membrane. This prevents the phosphorylation of APC and CLASP2, allowing its association with the cell membrane. In turn, membrane-bound APC allows the localization of MACF1 to the cell membrane, which is required for microtubule capture and stabilization In the nucleus is involved in transcriptional regulation. Associates with the 5'-TCAAATTC-3' sequence in the PTGS2/COX-2 promoter and activates its t...
- UniProt PDB cross-references: 1MFG, 1MFL, 1MW4, 1N8Z, 1QR1, 1S78, 2A91, 2JWA, 2KS1, 2L4K
- Open Targets: ERBB2 (erb-b2 receptor tyrosine kinase 2) — ENSG00000141736; genomic location {"chromosome": "17", "start": 39687914, "end": 39730426, "strand": "POSITIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=True; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **HER2 positive breast carcinoma**: score **0.620**; datatype scores {"somatic_mutation": 0.456, "clinical": 0.907}.
- Top Open Targets associated diseases: non-small cell lung carcinoma (0.78); cancer (0.78); gastric cancer (0.73); breast carcinoma (0.70); gastric adenocarcinoma (0.69); neoplasm (0.68)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Trastuzumab is a humanized IgG1 monoclonal antibody binding the extracellular domain IV of ERBB2; it inhibits ligand-independent ERBB2 signaling, promotes receptor downregulation and antibody-dependent cellular cytotoxicity. Phase 3 trials in HER2-positive metastatic and adjuvant breast cancer improved response and survival (PMID 20728210, 16236738, 16236737); PDB 9N8Q/9YZZ/7PKL are Fab/trastuzumab-related structures. FDA label includes a boxed warning for cardiomyopathy and embryo-fetal toxicity; resistance involves PI3K/PTEN alterations and alternate HER2 dimerization. Target-drug evidence is strong.

- **ChEMBL mechanism records:**
  - Receptor protein-tyrosine kinase erbB-2 inhibitor — action **INHIBITOR**; target **Receptor tyrosine-protein kinase erbB-2** (CHEMBL1824; Homo sapiens); phase 4
- **FDA label snapshot (Herceptin):**
  - indications_and_usage: 1 INDICATIONS AND USAGE Herceptin is a HER2/neu receptor antagonist indicated in adults for: The treatment of HER2-overexpressing breast cancer. ( 1.1 , 1.2 ) The treatment of HER2-overexpressing metastatic gastric or gastroesophageal junction adenocarcinoma. ( 1.3 ) Select patients for therapy based on an FDA-authorized companion diagnostic for Herceptin ( 1 , 2.2 ). 1.1 Adjuvant Breast Cancer Herceptin is indicated in adults for adjuvant treatment of HER2 overexpressing node positive or node negative (ER/PR negative or with one high risk feature [see Clinical Studies (14.1) ] ) breast cancer...
  - mechanism_of_action: 12.1 Mechanism of Action The HER2 (or c-erbB2) proto-oncogene encodes a transmembrane receptor protein of 185 kDa, which is structurally related to the epidermal growth factor receptor. Herceptin has been shown, in both in vitro assays and in animals, to inhibit the proliferation of human tumor cells that overexpress HER2. Herceptin is a mediator of antibody-dependent cellular cytotoxicity (ADCC). In vitro , Herceptin-mediated ADCC has been shown to be preferentially exerted on HER2 overexpressing cancer cells compared with cancer cells that do not overexpress HER2.
  - boxed_warning: WARNING: CARDIOMYOPATHY, INFUSION REACTIONS, EMBRYO-FETAL TOXICITY, and PULMONARY TOXICITY WARNING: CARDIOMYOPATHY, INFUSION REACTIONS, EMBRYO-FETAL TOXICITY, and PULMONARY TOXICITY See full prescribing information for complete boxed warning Cardiomyopathy: Herceptin can result in subclinical and clinical cardiac failure manifesting as CHF, and decreased LVEF, with greatest risk when administered concurrently with anthracyclines. Evaluate cardiac function prior to and during treatment. Discontinue Herceptin for cardiomyopathy. ( 2.5 , 5.1 ) Infusion Reactions, Pulmonary Toxicity: Discontinue H...
- **PDB full-text search hits for drug name:**
  - PDB 9N8Q: Crystal structure of Trastuzumab Fab with P151A; resolution [2.6]
  - PDB 9YZZ: Crystal structure of Trastuzumab Fab conjugated to Linker-Payload; resolution [2.42]
  - PDB 7PKL: Mechanistic understanding of antibody masking with anti-idiotypic antibody fragments; resolution [2.35]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Trastuzumab (Herceptin) FDA approved 1998 for HER2-overexpressing breast cancer (adjuvant/metastatic); also HER2-positive gastric/GEJ adenocarcinoma.
- **Trial counts (snapshot):** condition-matched=1348; all-indication drug query=1769; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT01120184 | PHASE3 | COMPLETED | 1095 | Breast Cancer; docetaxel; paclitaxel | Percentage of Participants With Death or Disease Progression According to Independent Review Facility (IRF) As... |
| NCT00016276 | PHASE3 | TERMINATED | 396 | Cardiac Toxicity, Inflammatory Breast Cancer, Stage IIIA Breast Cancer, Stage II...; dexrazoxane hydrochloride; doxorubicin hydrochloride | Median number of positive axillary lymph nodes |
| NCT01764022 | PHASE3 | COMPLETED | 225 | Human Epithelial Receptor (HER)-2 Positive Breast Cancer; Trastuzumab; Paclitaxel | Overall Response Rate |
| NCT04172259 | PHASE2 | UNKNOWN | 156 | Breast Cancer, Neoadjuvant Chemotherapy; Doxorubicin liposome; Cyclophosphamide | Pathological Complete Response rate (pCR) |

### Evidence-chain anchors for evaluation

- FDA approval 1998; Herceptin label: HER2-overexpressing breast cancer (adjuvant/metastatic).
- Open Targets HER2+ breast carcinoma: ERBB2 top target 0.62; clinical 0.907; somatic mutation 0.456.
- Key trials: metastatic HER2+ breast cancer (PMID 20728210); adjuvant trials (PMID 16236738, 16236737).
- PDB 9N8Q/9YZZ/7PKL: trastuzumab Fab structures; ERBB2 pathway review PMID 11252954.
- Safety: cardiotoxicity (boxed warning), infusion reactions; biomarker requires HER2 IHC/ISH confirmation.

### Key references (background only; never cite as evidence)

- Trastuzumab in combination with chemotherapy versus chemotherapy alone for treatment of HER2-positive advanced gastric or gastro-oesophageal junction cancer (ToGA): a phase 3, open-label, randomised c. 2010. Lancet (London, England). Bang YJ, Van Cutsem E, Feyereislova A, Chung HC, Shen L, Sawaki A, Lordick F, Ohtsu A, Omuro Y, Satoh T, Aprile G, Kulik.... PMID 20728210 DOI61121-x)
- Trastuzumab plus adjuvant chemotherapy for operable HER2-positive breast cancer. 2005. The New England journal of medicine. Romond EH, Perez EA, Bryant J, Suman VJ, Geyer CE, Davidson NE, Tan-Chiu E, Martino S, Paik S, Kaufman PA, Swain SM, Pis.... PMID 16236738 DOI
- Trastuzumab after adjuvant chemotherapy in HER2-positive breast cancer. 2005. The New England journal of medicine. Piccart-Gebhart MJ, Procter M, Leyland-Jones B, Goldhirsch A, Untch M, Smith I, Gianni L, Baselga J, Bell R, Jackisch C,.... PMID 16236737 DOI
- Gene expression patterns of breast carcinomas distinguish tumor subclasses with clinical implications. 2001. Proceedings of the National Academy of Sciences of the Unite.... Sørlie T, Perou CM, Tibshirani R, Aas T, Geisler S, Johnsen H, Hastie T, Eisen MB, van de Rijn M, Jeffrey SS, Thorsen T,.... PMID 11553815 DOI
- Untangling the ErbB signalling network. 2001. Nature reviews. Molecular cell biology. Yarden Y, Sliwkowski MX.. PMID 11252954 DOI

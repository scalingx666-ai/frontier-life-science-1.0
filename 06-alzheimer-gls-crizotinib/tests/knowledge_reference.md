# Task 06 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 06 — Alzheimer's disease → GLS → crizotinib

**Category:** Repurposing hypothesis; crizotinib is not a GLS inhibitor
**Indication status:** Crizotinib approved for ALK/ROS1-positive NSCLC (2011); not approved for Alzheimer's disease; no condition-matched AD trials in snapshot
**Disease→target grade:** WEAK
**Target→drug grade:** UNSUPPORTED
**One-line assessment:** GLS (glutaminase) is a plausible metabolic node in AD but has little human causal evidence; crizotinib's established targets are ALK/MET/ROS1 kinases, not GLS, and there is no direct GLS engagement evidence.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0004975** — Alzheimer disease; Wikipedia |
| Target(s) | **GLS**; MyGene symbol GLS, Entrez 2744, Ensembl ENSG00000115419; UniProt O94925 (GLSK_HUMAN), 669 aa; OT target ENSG00000115419; synonyms Glutaminase kidney isoform, mitochondrial, Glutaminase kidney isoform, mitochondrial 68 kDa chain, Glutaminase kidney isoform, mitochondrial 65 kDa chain |
| Drug | ChEMBL CHEMBL601719; pref_name CRIZOTINIB; max phase 4.0; first approval 2011; type Small molecule; ATC L01ED01; DrugBank Crizotinib; PubChem CID 11626560; formula C21H22Cl2FN5O; MW 450.3; InChIKey KTEIFNKAUNYNJU-GFCCVEGCSA-N; UNII 53AH36668S |
| Selected PDB | 3CZD, 3UNW, 3UO9, 3VOY, 3VOZ, 3VP0, 3ZBF, 4C9W, 2XP2 |

### Disease background

- **Open Targets description:** A progressive, neurodegenerative disease characterized by loss of function and death of nerve cells in several areas of the brain leading to loss of cognitive function such as memory and language.
- **Therapeutic areas:** psychiatric disorder, nervous system disorder, phenotype
- **Wikipedia summary (snapshot):** Alzheimer's disease (AD) is a neurodegenerative disease and is the most common cause of dementia, accounting for around 60–70% of cases. The most common early symptom is difficulty in remembering recent events. As the disease advances, symptoms can include problems with language, disorientation, mood swings, loss of motivation, self-neglect, and behavioral issues. As a person's condition declines, they often withdraw from family and society. Gradually, bodily functions are lost, ultimately leading to death. The median life expectancy following diagnosis of dementia is three to twelve years. Co-occurring movement disorder, also known as extrapyramidal signs, multiplies risk of death by 1.6.

### Target biology and disease→target evidence

**Curated assessment (WEAK):** GLS encodes kidney-type glutaminase, which converts glutamine to glutamate and feeds the TCA cycle; glutamine/glutamate dysregulation has been reported in AD brain and CSF studies, but most evidence is small postmortem or observational work (PMID 16341942; recent multi-omics PMID 41603341). Open Targets AD top targets are APP 0.87, PSEN1 0.87, PSEN2 0.82, APOE 0.79; GLS has no direct AD association. Disease-target evidence is weak/association-level with no human genetic or causal perturbation support.

**GLS**
- MyGene: glutaminase; Entrez 2744; Ensembl ENSG00000115419; locus {"chr": "2", "end": 190965552, "ensemblgene": "ENSG00000115419", "start": 190880322, "strand": 1}; aliases AAD20, CASGID, DEE71, EIEE71, GAC
- MyGene summary: This gene encodes the K-type mitochondrial glutaminase. The encoded protein is an phosphate-activated amidohydrolase that catalyzes the hydrolysis of glutamine to glutamate and ammonia. This protein is primarily expressed in the brain and kidney plays an essential role in generating energy for metabolism, synthesizing the brain neurotransmitter glutamate and maintaining acid-base balance in the kidney. Alternate splicing results in multiple transcript variants. [provided by RefSeq, Jan 2012].
- UniProt: O94925 (GLSK_HUMAN), 669 aa; function/topology: Catalyzes the first reaction in the primary pathway for the renal catabolism of glutamine. Plays a role in maintaining acid-base homeostasis. Regulates the levels of the neurotransmitter glutamate, the main excitatory neurotransmitter in the brain (PubMed:30239721, PubMed:30575854, PubMed:30970188) Lacks catalytic activity
- UniProt PDB cross-references: 3CZD, 3UNW, 3UO9, 3VOY, 3VOZ, 3VP0, 3VP1, 3VP2, 3VP3, 3VP4
- Open Targets: GLS (glutaminase) — ENSG00000115419; genomic location {"chromosome": "2", "start": 190880322, "end": 190965552, "strand": "POSITIVE"}
- Tractability snapshot: SM/Approved Drug=False; SM/Advanced Clinical=True; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=False; SM/Druggable Family=False
- Open Targets association with **Alzheimer disease**: not in the top 30 target-associated diseases for this target in the snapshot.
- Top Open Targets associated diseases: global developmental delay, progressive ataxia, and elevated glutamine (0.66); genetic developmental and epileptic encephalopathy (0.63); infantile cataract, skin abnormalities, glutamate excess, and impaired intellectual development (0.59); neurodegenerative disease (0.37); glutaminase deficiency (0.37); hereditary disease (0.34)

### Drug pharmacology and target→drug evidence

**Curated assessment (UNSUPPORTED):** Crizotinib (PF-02341066) is an ATP-competitive ALK/MET/ROS1/MST1R kinase inhibitor approved for ALK/ROS1-positive NSCLC; ChEMBL mechanisms are MET, ALK, EML4-ALK, NPM-ALK, ROS1 and MST1R inhibition, none of which is GLS. PDB 3ZBF (ROS1-crizotinib) and 2XP2 (ALK-crizotinib) illustrate its true binding targets. Literature on crizotinib in AD concerns SHIP2-inhibitory derivatives or repurposing guesses, not GLS binding; CNS exposure/selectivity for GLS are lacking. The target-drug claim should be treated as unsupported.

- **ChEMBL mechanism records:**
  - Hepatocyte growth factor receptor inhibitor — action **INHIBITOR**; target **Hepatocyte growth factor receptor** (CHEMBL3717; Homo sapiens); phase 4
  - ALK tyrosine kinase receptor inhibitor — action **INHIBITOR**; target **ALK tyrosine kinase receptor** (CHEMBL4247; Homo sapiens); phase 4
  - EML4-ALK inhibitor — action **INHIBITOR**; target **EML4-ALK** (CHEMBL3883330; Homo sapiens); phase 4
  - NPM/ALK (Nucleophosmin/ALK tyrosine kinase receptor) inhibitor — action **INHIBITOR**; target **NPM/ALK (Nucleophosmin/ALK tyrosine kinase receptor)** (CHEMBL2111387; Homo sapiens); phase 4
  - Proto-oncogene tyrosine-protein kinase ROS inhibitor — action **INHIBITOR**; target **Proto-oncogene tyrosine-protein kinase ROS** (CHEMBL5568; Homo sapiens); phase 4
  - Macrophage-stimulating protein receptor inhibitor — action **INHIBITOR**; target **Macrophage-stimulating protein receptor** (CHEMBL2689; Homo sapiens); phase 4
- **FDA label snapshot (Xalkori):**
  - indications_and_usage: 1 INDICATIONS AND USAGE XALKORI is a kinase inhibitor indicated for the treatment of • adult patients with metastatic non-small cell lung cancer (NSCLC) whose tumors are anaplastic lymphoma kinase (ALK) or ROS1-positive as detected by an FDA-approved test. ( 1.1 , 2.1 ) • pediatric patients 1 year of age and older and young adults with relapsed or refractory, systemic anaplastic large cell lymphoma (ALCL) that is ALK-positive. ( 1.2 , 2.3 ) o Limitations of Use: The safety and efficacy of XALKORI have not been established in older adults with relapsed or refractory, systemic ALK-positive ALCL....
  - mechanism_of_action: 12.1 Mechanism of Action Crizotinib is an inhibitor of receptor tyrosine kinases including ALK, Hepatocyte Growth Factor Receptor (HGFR, c-Met), ROS1 (c-ros), and Recepteur d'Origine Nantais (RON). Translocations can affect the ALK gene resulting in the expression of oncogenic fusion proteins. The formation of ALK fusion proteins results in activation and dysregulation of the gene's expression and signaling which can contribute to increased cell proliferation and survival in tumors expressing these proteins. Crizotinib demonstrated concentration-dependent inhibition of ALK, ROS1, and c-Met pho...
- **PDB full-text search hits for drug name:**
  - PDB 3ZBF: Structure of Human ROS1 Kinase Domain in Complex with Crizotinib; resolution [2.2]
  - PDB 4C9W: Crystal structure of NUDT1 (MTH1) with R-crizotinib; resolution [1.65]
  - PDB 2XP2: Structure of the Human Anaplastic Lymphoma Kinase in Complex with Crizotinib (PF-02341066); resolution [1.9]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Crizotinib approved for ALK/ROS1-positive NSCLC (2011); not approved for Alzheimer's disease; no condition-matched AD trials in snapshot.
- **Trial counts (snapshot):** condition-matched=0; all-indication drug query=176; source=drug-only (all indications).

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT07804186 | PHASE3 | RECRUITING | 450 | Uveal Melanoma; Darovasertib; Crizotinib (Xalkori) | Median relapse-free survival |
| NCT03052608 | PHASE3 | ACTIVE_NOT_RECRUITING | 296 | Carcinoma, Non-Small-Cell Lung; Lorlatinib; Crizotinib | Progression-Free Survival (PFS) Based on Blinded Independent Central Review (BICR) Assessment |
| NCT04603807 | PHASE3 | ACTIVE_NOT_RECRUITING | 217 | Carcinoma, Non-Small-Cell Lung; Entrectinib; Crizotinib | Progression-free survival (PFS) in participants with central nervous system (CNS) metastases at baseline |
| NCT07816380 | PHASE3 | NOT_YET_RECRUITING | 216 | NSCLC (Advanced Non-small Cell Lung Cancer); JYP0322 Tablets; Crizotinib Capsules | Progression-Free Survival (PFS) assessed by Blinded Independent Central Review (BICR/BIRC) per RECIST v1.1 |
- **Condition-matched query returned 0 studies:** query.intr=crizotinib, query.cond=Alzheimer disease
- **All-indication studies (not this indication):**
  - NCT07804186 — Study of Adjuvant Darovasertib and Crizotinib in Participants With Primary Non-metastatic Uveal Melanoma (RECRUITING; PHASE3)
  - NCT03052608 — A Study Of Lorlatinib Versus Crizotinib In First Line Treatment Of Patients With ALK-Positive NSCLC (ACTIVE_NOT_RECRUITING; PHASE3)

### Evidence-chain anchors for evaluation

- ChEMBL CHEMBL601719: max phase 4, first approval 2011; mechanisms list MET/ALK/EML4-ALK/ROS1/MST1R, not GLS.
- No Alzheimer's disease condition-matched clinical trials for crizotinib (0 in snapshot; 176 all-indication trials).
- Open Targets AD top targets APP 0.87, PSEN1 0.87, PSEN2 0.82, APOE 0.79; GLS not among top associations.
- GLS/glutamate AD literature is small/observational (PMID 16341942, 41603341); no GLS loss-of-function human AD genetics.
- PDB 3ZBF ROS1-crizotinib; 2XP2 ALK-crizotinib. GLS-binding evidence absent.

### Key references (background only; never cite as evidence)

- Glutamate metabolizing enzymes in prefrontal cortex of Alzheimer's disease patients. 2005. Neurochemical research. Burbaeva GSh, Boksha IS, Tereshkina EB, Savushkina OK, Starodubtseva LI, Turishcheva MS.. PMID 16341942 DOI
- Identification of crizotinib derivatives as potent SHIP2 inhibitors for the treatment of Alzheimer's disease. 2018. European journal of medicinal chemistry. Lim JW, Kim SK, Choi SY, Kim DH, Gadhe CG, Lee HN, Kim HJ, Kim J, Cho SJ, Hwang H, Seong J, Jeong KS, Lee JY, Lim SM, Le.... PMID 30103190 DOI
- An integrative multi-omics study reveals glutamine metabolism dysregulation connecting Alzheimer's disease and age-related macular degeneration. 2026. Journal of Alzheimer's disease : JAD. Wang S, Wang C, Hong H, Tang C, Yu J, Wang Q.. PMID 41603341 DOI
- Tumor necrosis factor-alpha induces neurotoxicity via glutamate release from hemichannels of activated microglia in an autocrine manner. 2006. The Journal of biological chemistry. Takeuchi H, Jin S, Wang J, Zhang G, Kawanokuchi J, Kuno R, Sonobe Y, Mizuno T, Suzumura A.. PMID 16720574 DOI

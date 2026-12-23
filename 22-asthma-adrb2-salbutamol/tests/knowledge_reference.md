# Task 22 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 22 — asthma → ADRB2 → salbutamol

**Category:** Approved short-acting beta2-adrenergic agonist (asthma bronchospasm)
**Indication status:** Salbutamol/albuterol approved 1981; FDA label for treatment/prevention of bronchospasm in reversible obstructive airway disease
**Disease→target grade:** STRONG
**Target→drug grade:** STRONG
**One-line assessment:** Beta2-adrenergic receptor (ADRB2) activation relaxes airway smooth muscle and rapidly reverses bronchospasm; salbutamol is a short-acting beta2 agonist with strong symptomatic efficacy, but it is a rescue bronchodilator rather than an anti-inflammatory disease-modifying therapy.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0004979** — asthma; Wikipedia |
| Target(s) | **ADRB2**; MyGene symbol ADRB2, Entrez 154, Ensembl ENSG00000169252; UniProt P07550 (ADRB2_HUMAN), 413 aa; OT target ENSG00000169252; synonyms Beta-2 adrenergic receptor, Beta-2 adrenoceptor, ADRB2 |
| Drug | ChEMBL CHEMBL714; pref_name ALBUTEROL; max phase 4.0; first approval 1981; type Small molecule; ATC R03AC02, R03CC02; DrugBank Albuterol; PubChem CID 2083; formula C13H21NO3; MW 239.31; InChIKey NDAUXUAQIAJITI-UHFFFAOYSA-N; UNII QF8SVZ843E |
| Selected PDB | 1GQ4, 2R4R, 2R4S, 2RH1, 3D4S, 3KJ6, 2Y04, 7DHI, 6H7M |

### Disease background

- **Open Targets description:** A bronchial disease that is characterized by chronic inflammation and narrowing of the airways, which is caused by a combination of environmental and genetic factors resulting in recurring periods of wheezing (a whistling sound while breathing), chest tightness, shortness of breath, mucus production and coughing. The symptoms appear due to a variety of triggers such as allergens, irritants, respiratory infections, weather changes, exercise, stress, reflux disease, medications, foods and emotional anxiety.
- **Therapeutic areas:** phenotype, respiratory or thoracic disease
- **Wikipedia summary (snapshot):** Asthma is a common long-term inflammatory disease of the airways. It is characterized by variable and recurring symptoms and reduced lung function. Symptoms include episodes of wheezing, coughing, chest tightness, and shortness of breath. A sudden worsening of asthma symptoms sometimes called an asthma attack or an asthma exacerbation can occur when allergens, pollen, dust, or other particles are inhaled into the lungs, causing the bronchioles to constrict and produce mucus, which then restricts oxygen flow to the alveoli. These may occur a few times a day or a few times per week. Depending on the person, asthma symptoms may become worse at night or with exercise.

### Target biology and disease→target evidence

**Curated assessment (STRONG):** ADRB2 is a Gs-coupled seven-transmembrane receptor on airway smooth muscle; beta2 activation raises cAMP and causes bronchodilation. Open Targets asthma-ADRB2 association is 0.634 (literature 0.879, clinical 0.999); ADRB2 variants (Arg16Gly, Gln27Glu) modify bronchodilator response and asthma control, but asthma is a heterogeneous inflammatory disease and beta2 agonists do not treat underlying type-2 inflammation. Disease-target evidence is strong for the bronchospasm phenotype, not for asthma remission.

**ADRB2**
- MyGene: adrenoceptor beta 2; Entrez 154; Ensembl ENSG00000169252; locus {"chr": "5", "end": 148828623, "ensemblgene": "ENSG00000169252", "start": 148826611, "strand": 1}; aliases ADRB2R, ADRBR, ARB2, B2AR, BAR
- MyGene summary: This gene encodes beta-2-adrenergic receptor which is a member of the G protein-coupled receptor superfamily. This receptor is directly associated with one of its ultimate effectors, the class C L-type calcium channel Ca(V)1.2. This receptor-channel complex also contains a G protein, an adenylyl cyclase, cAMP-dependent kinase, and the counterbalancing phosphatase, PP2A. The assembly of the signaling complex provides a mechanism that ensures specific and rapid signaling by this G protein-coupled...
- UniProt: P07550 (ADRB2_HUMAN), 413 aa; function/topology: G protein-coupled receptor for catecholamines that couples to both G(s) and G(i) proteins, activating bifurcated signaling pathways (PubMed:2831218, PubMed:7915137). ADRB2 binds epinephrine (Epi) with an approximately 30-fold greater affinity than norepinephrine (NE) (PubMed:2831218, PubMed:33093660, PubMed:7915137). In the heart, Epi- and NE-activated ADRB2 induces rapid and slow cardiomyocyte contraction rate, respectively (By similarity). Both NE and Epi promote coupling to G(s)/PKA pathway to regulate myocyte contraction rate (By similarity). Epi also promotes ADRB2 coupling to G(i) proteins to exert cardioprotective effects especially in the conditions of hypoxia and oxidative stress through the G(i)/PI3K/Akt signaling pathway (By similarity). ADRB2-G(s) signaling delivers pro-apoptotic signals in cardiomyocytes although G(i)-mediated survival effect appears to predominate (By simil...
- UniProt PDB cross-references: 1GQ4, 2R4R, 2R4S, 2RH1, 3D4S, 3KJ6, 3NY8, 3NY9, 3NYA, 3P0G
- Open Targets: ADRB2 (adrenoceptor beta 2) — ENSG00000169252; genomic location {"chromosome": "5", "start": 148826611, "end": 148828623, "strand": "POSITIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=True; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **asthma**: score **0.634**; datatype scores {"literature": 0.879, "rna_expression": 0.017, "clinical": 0.999}.
- Top Open Targets associated diseases: asthma (0.63); chronic obstructive pulmonary disease (0.63); open-angle glaucoma (0.62); hypertensive disorder (0.62); glaucoma (0.62); myocardial infarction (0.61)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Salbutamol (albuterol) is a short-acting beta2-adrenergic receptor agonist (partial agonist); ChEMBL mechanism: beta-2 adrenergic receptor agonist (CHEMBL210, max phase 4). PDB 7DHI is a cryo-EM structure of the beta2-adrenergic receptor-Gs complex bound to salbutamol, and 6H7M/2Y04 show related receptor complexes. FDA approval 1981; rapid onset makes it first-line rescue therapy for acute bronchospasm. Caveats: tachycardia, tremor, hypokalemia, tolerance, and overuse reflecting uncontrolled inflammation; SMART regimens use ICS-formoterol rather than SABA monotherapy.

- **ChEMBL mechanism records:**
  - Beta-2 adrenergic receptor agonist — action **AGONIST**; target **Beta-2 adrenergic receptor** (CHEMBL210; Homo sapiens); phase 4
- **FDA label snapshot (Albuterol Sulfate HFA):**
  - indications_and_usage: 1 INDICATIONS AND USAGE Albuterol Sulfate HFA is a beta 2 -adrenergic agonist indicated for: Treatment or prevention of bronchospasm in adult and pediatric patients aged 4 years and older with reversible obstructive airway disease. ( 1.1 ) Prevention of exercise-induced bronchospasm in adult and pediatric patients aged 4 years and older. ( 1.2 ) 1.1 Bronchospasm Albuterol Sulfate HFA Inhalation Aerosol is indicated for the treatment or prevention of bronchospasm in adult and pediatric patients aged 4 years and older with reversible obstructive airway disease. 1.2 Exercise-Induced Bronchospasm...
  - mechanism_of_action: 12.1 Mechanism of Action In vitro studies and in vivo pharmacologic studies have demonstrated that albuterol has a preferential effect on beta 2 -adrenergic receptors compared with isoproterenol. Although beta 2 -adrenoceptors are the predominant adrenergic receptors in bronchial smooth muscle and beta 1 -adrenoceptors are the predominant receptors in the heart, there are also beta 2 -adrenoceptors in the human heart comprising 10% to 50% of the total beta-adrenoceptors. The precise function of these receptors has not been established, but their presence raises the possibility that even select...
- **PDB full-text search hits for drug name:**
  - PDB 2Y04: TURKEY BETA1 ADRENERGIC RECEPTOR WITH STABILISING MUTATIONS AND BOUND PARTIAL AGONIST SALBUTAMOL; resolution [3.05]
  - PDB 7DHI: Cryo-EM structure of the partial agonist salbutamol-bound beta2 adrenergic receptor-Gs protein complex.; resolution [3.26]
  - PDB 6H7M: ACTIVATED TURKEY BETA1 ADRENOCEPTOR WITH BOUND PARTIAL AGONIST SALBUTAMOL AND NANOBODY Nb6B9; resolution [2.76]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Salbutamol/albuterol approved 1981; FDA label for treatment/prevention of bronchospasm in reversible obstructive airway disease.
- **Trial counts (snapshot):** condition-matched=486; all-indication drug query=954; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT03890666 | PHASE4 | COMPLETED | 333 | Asthma; Albuterol eMDPI DS; albuterol | Percentage of Participants Achieving Meaningful Asthma Improvement at the End of 12-Week Treatment Period |
| NCT06272370 | PHASE4 | COMPLETED | 103 | Asthma, Bronchial Diseases, Respiratory Tract Infections, Lung Diseases, Obstruc...; Asthma Symptom Monitoring online tools; Inhaled Steroids | Asthma Control as Measured by the Asthma Control Test (ACT) |
| NCT07954492 | PHASE4 | NOT_YET_RECRUITING | 80 | Asthma Exacerbations; Ipratropium Bromide; Salbutamol | Change in Peak Expiratory Flow Rate (PEFR) From Baseline to 60 Minutes |
| NCT00272753 | PHASE4 | COMPLETED | 20 | Asthma; budesonide/formoterol Turbuhaler; formoterol Turbuhaler | The decrease in lung function (FEV1) after the third AMP provocation test. |

### Evidence-chain anchors for evaluation

- Approval 1981; ChEMBL CHEMBL714 max phase 4; mechanism = beta-2 adrenergic receptor agonist.
- PDB 7DHI: beta2-adrenergic receptor-Gs-salbutamol cryo-EM complex.
- Open Targets asthma-ADRB2: 0.634; clinical 0.999; literature 0.879.
- Trials: 486 condition-matched asthma trials; comparative inhaled salbutamol/beclomethasone study PMID 3106449.
- SABA treats bronchospasm, not airway inflammation; guideline overuse/reliever vs controller distinction matters.

### Key references (background only; never cite as evidence)

- Comparative effects of inhaled salbutamol, sodium cromoglycate, and beclomethasone dipropionate on allergen-induced early asthmatic responses, late asthmatic responses, and increased bronchial respons. 1987. The Journal of allergy and clinical immunology. Cockcroft DW, Murdock KY.. PMID 3106449 DOI90204-1)
- Serevent nationwide surveillance study: comparison of salmeterol with salbutamol in asthmatic patients who require regular bronchodilator treatment. 1993. BMJ (Clinical research ed.). Castle W, Fuller R, Hall J, Palmer J.. PMID 8098238 DOI

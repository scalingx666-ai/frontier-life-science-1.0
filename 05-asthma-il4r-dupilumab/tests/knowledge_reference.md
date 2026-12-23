# Task 05 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 05 — asthma → IL4R → dupilumab

**Category:** Approved anti-IL4Ralpha monoclonal antibody (type-2 asthma, atopic dermatitis, CRSwNP, EoE)
**Indication status:** FDA approved 2017 (atopic dermatitis) and 2018 (moderate-to-severe eosinophilic/oral-corticosteroid-dependent asthma); additional type-2 indications
**Disease→target grade:** STRONG
**Target→drug grade:** STRONG
**One-line assessment:** IL4Ralpha is a genetically and clinically validated node shared by IL-4 and IL-13 signaling in type-2 inflammation; dupilumab blocks IL-4Ralpha with clear lung-function and exacerbation benefits in eosinophilic/type-2 asthma, though not all asthma phenotypes respond.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0004979** — asthma; Wikipedia |
| Target(s) | **IL4R**; MyGene symbol IL4R, Entrez 3566, Ensembl ENSG00000077238; UniProt P24394 (IL4RA_HUMAN), 825 aa; OT target ENSG00000077238; synonyms Interleukin-4 receptor subunit alpha, Soluble interleukin-4 receptor subunit alpha, IL-4 receptor subunit alpha |
| Drug | ChEMBL CHEMBL2108675; pref_name DUPILUMAB; max phase 4.0; first approval 2017; type Antibody; ATC D11AH05 |
| Selected PDB | 1IAR, 1IRS, 3BPL, 3BPN, 3BPO, 5E4E, 6WG8, 6WGB, 6WGJ |

### Disease background

- **Open Targets description:** A bronchial disease that is characterized by chronic inflammation and narrowing of the airways, which is caused by a combination of environmental and genetic factors resulting in recurring periods of wheezing (a whistling sound while breathing), chest tightness, shortness of breath, mucus production and coughing. The symptoms appear due to a variety of triggers such as allergens, irritants, respiratory infections, weather changes, exercise, stress, reflux disease, medications, foods and emotional anxiety.
- **Therapeutic areas:** phenotype, respiratory or thoracic disease
- **Wikipedia summary (snapshot):** Asthma is a common long-term inflammatory disease of the airways. It is characterized by variable and recurring symptoms and reduced lung function. Symptoms include episodes of wheezing, coughing, chest tightness, and shortness of breath. A sudden worsening of asthma symptoms sometimes called an asthma attack or an asthma exacerbation can occur when allergens, pollen, dust, or other particles are inhaled into the lungs, causing the bronchioles to constrict and produce mucus, which then restricts oxygen flow to the alveoli. These may occur a few times a day or a few times per week. Depending on the person, asthma symptoms may become worse at night or with exercise.

### Target biology and disease→target evidence

**Curated assessment (STRONG):** IL4R encodes the alpha chain shared by the IL-4/IL-13 receptor complexes, which drive IgE synthesis, eosinophilia, mucus and airway hyperresponsiveness. IL4RA variants (e.g., Ile50Val) have been associated with atopic asthma and a common IL4R variant promotes conversion of regulatory T cells; Open Targets gives asthma-IL4R association 0.745 (genetic_association 0.947, clinical 0.969; asthma top targets FLG/IL4R/TSLP). Disease-target evidence is strong for type-2/eosinophilic asthma but must be qualified because non-type-2 asthma is a different phenotype.

**IL4R**
- MyGene: interleukin 4 receptor; Entrez 3566; Ensembl ENSG00000077238; locus {"chr": "16", "end": 27365558, "ensemblgene": "ENSG00000077238", "start": 27313462, "strand": 1}; aliases CD124, IL-4RA, IL4RA
- MyGene summary: This gene encodes the alpha chain of the interleukin-4 receptor, a type I transmembrane protein that can bind interleukin 4 and interleukin 13 to regulate IgE production. The encoded protein also can bind interleukin 4 to promote differentiation of Th2 cells. A soluble form of the encoded protein can be produced by proteolysis of the membrane-bound protein, and this soluble form can inhibit IL4-mediated cell proliferation and IL5 upregulation by T-cells. Allelic variations in this gene have been...
- UniProt: P24394 (IL4RA_HUMAN), 825 aa; function/topology: Receptor for both interleukin 4 and interleukin 13 (PubMed:17030238). Couples to the JAK1/2/3-STAT6 pathway. The IL4 response is involved in promoting Th2 differentiation. The IL4/IL13 responses are involved in regulating IgE production and, chemokine and mucus production at sites of allergic inflammation. In certain cell types, can signal through activation of insulin receptor substrates, IRS1/IRS2 Soluble IL4R (sIL4R) inhibits IL4-mediated cell proliferation and IL5 up-regulation by T-cells
- UniProt PDB cross-references: 1IAR, 1IRS, 3BPL, 3BPN, 3BPO, 5E4E, 6OEL, 6WGL, 8K4Q, 8Z8L
- Open Targets: IL4R (interleukin 4 receptor) — ENSG00000077238; genomic location {"chromosome": "16", "start": 27313462, "end": 27365558, "strand": "POSITIVE"}
- Tractability snapshot: SM/Approved Drug=False; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=False; SM/High-Quality Ligand=False; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=False; SM/Druggable Family=False
- Open Targets association with **asthma**: score **0.745**; datatype scores {"literature": 0.655, "animal_model": 0.403, "genetic_association": 0.947, "clinical": 0.969}.
- Top Open Targets associated diseases: asthma (0.75); atopic eczema (0.70); Nasal polyposis (0.55); childhood onset asthma (0.52); respiratory system disorder (0.52); Wheezing (0.51)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Dupilumab is a fully human monoclonal antibody that binds IL-4Ralpha and blocks IL-4 and IL-13 signaling; PDB 6WG8, 6WGB and 6WGJ are Fab/dupilumab structures. Pivotal asthma trials (QUEST/LIBERTY ASTHMA; PMID 29782217) showed reduced exacerbations and improved FEV1 in uncontrolled moderate-to-severe asthma; the FDA label covers asthma, atopic dermatitis, chronic rhinosinusitis with nasal polyps, eosinophilic esophagitis and other type-2 diseases. Target engagement and clinical validation are both strong; conjunctivitis and injection-site reactions are class adverse events.

- **ChEMBL mechanism records:**
  - Interleukin-4 receptor subunit alpha antagonist — action **ANTAGONIST**; target **Interleukin-4 receptor subunit alpha** (CHEMBL3580490; Homo sapiens); phase 4
- **FDA label snapshot (Dupixent):**
  - indications_and_usage: 1 INDICATIONS AND USAGE DUPIXENT is an interleukin-4 receptor alpha antagonist indicated: Atopic Dermatitis for the treatment of adult and pediatric patients aged 6 months and older with moderate-to-severe AD whose disease is not adequately controlled with topical prescription therapies or when those therapies are not advisable. DUPIXENT can be used with or without topical corticosteroids. ( 1.1 ) Asthma as an add-on maintenance treatment of adult and pediatric patients aged 6 years and older with moderate-to-severe asthma characterized by an eosinophilic phenotype or with oral corticosteroid...
  - mechanism_of_action: 12.1 Mechanism of Action Dupilumab is a human monoclonal IgG4 antibody that inhibits interleukin-4 (IL-4) and interleukin-13 (IL-13) signaling by specifically binding to the IL-4Rα subunit shared by the IL-4 and IL-13 receptor complexes. Dupilumab inhibits IL-4 signaling via the Type I receptor and both IL-4 and IL-13 signaling through the Type II receptor. Inflammation driven by IL-4 and IL-13 is an important component in the pathogenesis of asthma, AD, CRSwNP, EoE, PN, COPD, CSU, BP, and AFRS. Multiple cell types that express IL-4Rα (e.g., mast cells, basophils, eosinophils, macrophages, lym...
- **PDB full-text search hits for drug name:**
  - PDB 6WG8: Fab portion of dupilumab with Crystal Kappa design; resolution [1.36]
  - PDB 6WGB: Crystal structure of the fab portion of dupilumab; resolution [1.99]
  - PDB 6WGJ: Fab portion of dupilumab with Crystal Kappa design and no interchain disulfide; resolution [1.9]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** FDA approved 2017 (atopic dermatitis) and 2018 (moderate-to-severe eosinophilic/oral-corticosteroid-dependent asthma); additional type-2 indications.
- **Trial counts (snapshot):** condition-matched=61; all-indication drug query=315; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT05097287 | PHASE4 | ACTIVE_NOT_RECRUITING | 1339 | Asthma; Dupilumab; Placebo | Rate of change from week 8 to week 52 on post-BD FEV1 slope in FeNO population |
| NCT05942222 | PHASE4 | ACTIVE_NOT_RECRUITING | 220 | Chronic Rhinosinusitis With Nasal Polyps, Asthma; Eosinophilic, Eosinophilia; dupilumab; mepolizumab | SNOT-22 |
| NCT06385236 | PHASE4 | RECRUITING | 120 | Moderate to Severe Asthma; Dupilumab; Benralizumab | Predicting asthma outcomes and therapeutic responses |
| NCT04203797 | PHASE4 | COMPLETED | 40 | Asthma; dupilumab; Matching placebo | Change From Baseline to Week 12 in Constant Work Rate Exercise Endurance Time - CWRET (Constant Work Rate Exer... |

### Evidence-chain anchors for evaluation

- Open Targets asthma-IL4R: 0.745; genetic_association 0.947; clinical 0.969.
- ChEMBL mechanism: IL-4 receptor subunit alpha antagonist (CHEMBL3580490); first approval 2017 (max phase 4).
- Key trial: LIBERTY ASTHMA QUEST (PMID 29782217) in moderate-to-severe uncontrolled asthma; AD trials PMID 27690741.
- Genetic association: IL4RA Ile50Val (PMID 9620765) and IL4R Treg variant (PMID 27479084).
- Phenotype caveat: response is concentrated in eosinophilic/high-FeNO/type-2 asthma; a report claiming universal asthma benefit overreaches.

### Key references (background only; never cite as evidence)

- Dupilumab Efficacy and Safety in Moderate-to-Severe Uncontrolled Asthma. 2018. The New England journal of medicine. Castro M, Corren J, Pavord ID, Maspero J, Wenzel S, Rabe KF, Busse WW, Ford L, Sher L, FitzGerald JM, Katelaris C, Tohda.... PMID 29782217 DOI
- Two Phase 3 Trials of Dupilumab versus Placebo in Atopic Dermatitis. 2016. The New England journal of medicine. Simpson EL, Bieber T, Guttman-Yassky E, Beck LA, Blauvelt A, Cork MJ, Silverberg JI, Deleuran M, Kataoka Y, Lacour JP, K.... PMID 27690741 DOI
- Ile50Val variant of IL4R alpha upregulates IgE synthesis and associates with atopic asthma. 1998. Nature genetics. Mitsuyasu H, Izuhara K, Mao XQ, Gao PS, Arinobu Y, Enomoto T, Kawai M, Sasaki S, Dake Y, Hamasaki N, Shirakawa T, Hopkin.... PMID 9620765 DOI
- An asthma-associated IL4R variant exacerbates airway inflammation by promoting conversion of regulatory T cells to TH17-like cells. 2016. Nature medicine. Massoud AH, Charbonnier LM, Lopez D, Pellegrini M, Phipatanakul W, Chatila TA.. PMID 27479084 DOI
- Efficacy and safety of dupilumab in patients with severe chronic rhinosinusitis with nasal polyps (LIBERTY NP SINUS-24 and LIBERTY NP SINUS-52): results from two multicentre, randomised, double-blind,. 2019. Lancet (London, England). Bachert C, Han JK, Desrosiers M, Hellings PW, Amin N, Lee SE, Mullol J, Greos LS, Bosso JV, Laidlaw TM, Cervin AU, Maspe.... PMID 31543428 DOI31881-1)

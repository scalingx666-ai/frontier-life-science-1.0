# Frontier Life Science Bench 1.0 — 33-Task Biomedical Knowledge Base

**Purpose.** Consolidated reference knowledge for the 33 disease→target→drug tasks in Frontier Life Science Bench 1.0, prepared as an evidence-anchor knowledge base for Freehand George / judge calibration and quantitative evaluation. 

**Retrieval snapshot.** Compiled 2026-12-22/23 from public sources: Open Targets Platform GraphQL (disease/target associations, tractability, genetics), UniProtKB REST, MyGene.info, MyChem.info, ChEMBL REST (molecules, mechanisms, targets), PubChem PUG REST, openFDA drug labels, ClinicalTrials.gov API v2, Europe PMC REST (literature metadata/abstracts), RCSB PDB search/Data API, and Wikipedia summaries. The exact source records were retrieved programmatically and cross-checked with curated topic notes; IDs, approval years, trial counts and literature counts are snapshot-specific and may change.

**Restricted use.** This file is a judge/organizer reference. The benchmark task instructions forbid task-solving agents from consulting sources that state conclusions (PubMed, Open Targets, ChEMBL, Wikipedia, etc.); do **not** provide this file to solver agents.

**Critical caveats for use.** (1) Evidence grades below are editorial syntheses for judging, not regulatory determinations. (2) The benchmark grades the evidence the agent *submits the analysis and raw data it retrieves*, not whether the answer matches a pre-computed label. (3) Two links are independent: a drug can be approved for a disease through a different target (e.g., baricitinib in COVID-19 or sildenafil in AD), and a target can be strongly disease-linked while the specific drug is inactive at it (e.g., CFTR p.Phe312del with ivacaftor). (4) Model identities, benchmark scores and drug discovery provenance should not substitute for primary evidence. (5) The curated literature lists are representative, not exhaustive; the retrieved source counts and database IDs are provided so a judge can verify claims against primary sources.

**Evidence-grade legend used in this document**

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor). 

**Suggested scoring interpretation for Freehand George.** Use the two link grades as priors, not labels: award evidence credit for the strength of *the submitted raw-data analysis*; downgrade overclaims that equate association with causality, docking with binding, phenotype reversal with target engagement, or drug approval for a different indication/pathway with proof for the task triplet. Always check whether the specific drug's primary mechanism matches the task target, whether the disease subtype/variant matches the evidence, and whether human vs preclinical evidence is distinguished.

## 1. Portfolio summary

| # | Disease → Target → Drug | Category | D→T | T→D | Indication / key caveat |
|---:|---|---|---|---|---|
| 01 | idiopathic pulmonary fibrosis → TNIK → rentosertib | Investigational first-in-class AI-discovered target; early clinical validation | **MODERATE** | **MODERATE** | Not approved; phase 2a reported; phase 3 NCT07687459 recruiting (planned n=320, primary annual FVC decline over 52 weeks) |
| 02 | psoriasis → TYK2 → deucravacitinib | Approved selective TYK2 allosteric inhibitor (plaque psoriasis) | **STRONG** | **STRONG** | FDA approved 2022 (Sotyktu) for moderate-to-severe plaque psoriasis |
| 03 | COVID-19 → AAK1 → baricitinib | Approved JAK1/2 inhibitor repurposed for COVID-19; AAK1 is a proposed off-target mechanism | **WEAK** | **MODERATE** | Baricitinib approved for rheumatoid arthritis (2017); authorized/approved for hospitalized COVID-19 in several jurisdictions; mechanism of COVID benefit attributed primarily to JAK1/JAK2 inhibition |
| 04 | ER-positive RB-deficient breast cancer → PRMT5 → pemrametostat | Investigational PRMT5 inhibitor in ER+/RB-deficient breast cancer (CDK4/6-inhibitor resistance) | **MODERATE** | **STRONG** | Not approved; pemrametostat (GSK3326595) max phase 2; phase 1 completed; breast cancer window trial completed; an MDS trial terminated |
| 05 | asthma → IL4R → dupilumab | Approved anti-IL4Ralpha monoclonal antibody (type-2 asthma, atopic dermatitis, CRSwNP, EoE) | **STRONG** | **STRONG** | FDA approved 2017 (atopic dermatitis) and 2018 (moderate-to-severe eosinophilic/oral-corticosteroid-dependent asthma); additional type-2 indications |
| 06 | Alzheimer's disease → GLS → crizotinib | Repurposing hypothesis; crizotinib is not a GLS inhibitor | **WEAK** | **UNSUPPORTED** | Crizotinib approved for ALK/ROS1-positive NSCLC (2011); not approved for Alzheimer's disease; no condition-matched AD trials in snapshot |
| 07 | osteoarthritis → CTSS → riluzole | Repurposing hypothesis (riluzole in osteoarthritis via CTSS/NOS1); not approved for OA | **WEAK** | **WEAK** | Riluzole approved for ALS (1995); no condition-matched OA trials in snapshot |
| 08 | Alzheimer's disease with TDP-43 pathology → TYK2 → deucravacitinib | Emerging neuroimmune hypothesis; TYK2 allosteric inhibitor in AD with TDP-43 pathology | **MODERATE** | **MODERATE** | Deucravacitinib approved for plaque psoriasis (2022); no Alzheimer's disease trials in snapshot |
| 09 | malignant pleural mesothelioma → BUB1 → BAY-1816032 | Preclinical genetic dependency (BUB1) with a tool kinase inhibitor (BAY-1816032) in malignant pleural mesothelioma | **MODERATE** | **MODERATE** | BAY-1816032 not approved; no registered clinical trials; ChEMBL max phase not defined |
| 10 | COVID-19 → PARP1 → CVL218 | AI/integrative repurposing hypothesis: PARP1 inhibitor CVL218 for COVID-19 | **WEAK** | **MODERATE** | CVL218 (mefuparib) is an investigational PARP1/2 inhibitor in phase 1/2 solid-tumor trial NCT06078670; no COVID-19 trials in snapshot |
| 11 | cystic fibrosis → CFTR → ivacaftor | Variant-specific negative pharmacology: CFTR p.Phe312del with ivacaftor | **STRONG** | **UNSUPPORTED** | Ivacaftor approved 2012 for cystic fibrosis patients with responsive CFTR mutations; p.Phe312del showed negligible response in functional study, so the variant-specific target-drug claim is not supported |
| 12 | clear cell renal cell carcinoma → EPAS1 → belzutifan | Approved first-in-class HIF-2alpha inhibitor (VHL-associated ccRCC and advanced RCC) | **STRONG** | **STRONG** | Belzutifan (Welireg) FDA approved 2021 for VHL disease-associated RCC/other VHL tumors; later approved for advanced RCC after prior therapy |
| 13 | chronic myeloid leukemia → ABL1/BCR → imatinib | Approved BCR-ABL1 tyrosine kinase inhibitor (chronic myeloid leukemia) | **STRONG** | **STRONG** | Imatinib FDA approved 2001 for Philadelphia chromosome-positive CML (also KIT/PDGFR-driven diseases) |
| 14 | HER2-overexpressing breast cancer → ERBB2 → trastuzumab | Approved anti-HER2 monoclonal antibody (HER2-overexpressing breast cancer) | **STRONG** | **STRONG** | Trastuzumab (Herceptin) FDA approved 1998 for HER2-overexpressing breast cancer (adjuvant/metastatic); also HER2-positive gastric/GEJ adenocarcinoma |
| 15 | EGFR-mutant non-small cell lung cancer → EGFR → osimertinib | Approved third-generation EGFR tyrosine kinase inhibitor (EGFR-mutant NSCLC) | **STRONG** | **STRONG** | Osimertinib (Tagrisso) FDA approved 2015 for EGFR T790M-mutant NSCLC; expanded to first-line EGFR-mutant NSCLC, adjuvant therapy and combination settings |
| 16 | BRAF V600E melanoma → BRAF → vemurafenib | Approved BRAF V600E inhibitor (BRAF V600E melanoma) | **STRONG** | **STRONG** | Vemurafenib (Zelboraf) FDA approved 2011 for BRAF V600E-mutant unresectable/metastatic melanoma; also Erdheim-Chester disease |
| 17 | ATTR cardiomyopathy → TTR → tafamidis | Approved transthyretin kinetic stabiliser (ATTR cardiomyopathy) | **STRONG** | **STRONG** | Tafamidis (Vyndaqel/Vyndamax) FDA approved 2019 for ATTR cardiomyopathy (wild-type or hereditary) to reduce cardiovascular mortality/hospitalizations; also approved for ATTR polyneuropathy |
| 18 | episodic migraine → CALCRL/RAMP1 → erenumab | Approved CGRP receptor monoclonal antibody (episodic/chronic migraine prevention) | **STRONG** | **STRONG** | Erenumab (Aimovig) FDA approved 2018 for preventive treatment of migraine in adults |
| 19 | allergic rhinitis → HRH1 → chlorphenamine | Approved first-generation H1 antihistamine (allergic rhinitis) | **STRONG** | **STRONG** | Chlorphenamine (chlorpheniramine) approved 1950; OTC for hay fever/allergic rhinitis symptoms |
| 20 | peptic ulcer disease / GERD → ATP4A/ATP4B → omeprazole | Approved proton pump inhibitor (GERD / peptic ulcer disease) | **STRONG** | **STRONG** | Omeprazole approved 1989; FDA OTC label for frequent heartburn; prescription forms for GERD, erosive esophagitis, H. pylori ulcer and Zollinger-Ellison syndrome |
| 21 | acute pain and fever → PTGS1/PTGS2 → ibuprofen | Approved nonselective NSAID (acute pain and fever) | **STRONG** | **STRONG** | Ibuprofen approved 1974; OTC label for minor aches/pain and fever |
| 22 | asthma → ADRB2 → salbutamol | Approved short-acting beta2-adrenergic agonist (asthma bronchospasm) | **STRONG** | **STRONG** | Salbutamol/albuterol approved 1981; FDA label for treatment/prevention of bronchospasm in reversible obstructive airway disease |
| 23 | hypertension → CACNA1C → nifedipine | Approved L-type calcium channel blocker (hypertension) | **STRONG** | **STRONG** | Nifedipine approved 1981; extended-release formulations for hypertension and vasospastic/stable angina |
| 24 | gout → XDH → allopurinol | Approved xanthine oxidase inhibitor (gout) | **STRONG** | **STRONG** | Allopurinol approved 1966 for gout/hyperuricemia and tumor lysis-related uric acid management |
| 25 | Fabry disease → GLA → migalastat | Approved pharmacological chaperone (Fabry disease; amenable GLA variants only) | **STRONG** | **STRONG** | Migalastat (Galafold) approved 2016 EU/2018 US for Fabry disease patients with amenable GLA variants |
| 26 | heart failure with reduced ejection fraction → SLC5A2 → dapagliflozin | Approved SGLT2 inhibitor for HFrEF/CKD/T2D; cardiac benefit mechanism incompletely explained by SGLT2 | **STRONG** | **STRONG** | Dapagliflozin (Farxiga) approved 2012 for type 2 diabetes; 2020 for HFrEF and CKD; 2021 for HFpEF in some regions |
| 27 | influenza A/B infection → PA → baloxavir | Approved influenza cap-dependent endonuclease inhibitor (influenza A/B) | **STRONG** | **STRONG** | Baloxavir marboxil (Xofluza) FDA approved 2018 for acute uncomplicated influenza in patients >=12 years (later younger ages); single-dose oral |
| 28 | hereditary angioedema → KLKB1 → lanadelumab | Approved KLKB1 monoclonal antibody (hereditary angioedema prophylaxis) | **STRONG** | **STRONG** | Lanadelumab (Takhzyro) FDA approved 2018 for prophylaxis to prevent hereditary angioedema attacks in patients >=12 years (later >=2 years) |
| 29 | atherosclerotic cardiovascular disease → ACLY → bempedoic acid | Approved ACLY inhibitor (ASCVD risk reduction / LDL-C lowering) | **STRONG** | **STRONG** | Bempedoic acid (Nexletol) FDA approved 2020 for LDL-C lowering; also combination with ezetimibe (Nexlizet); CLEAR Outcomes demonstrated MACE reduction in statin-intolerant patients |
| 30 | pyruvate kinase deficiency → PKLR → mitapivat | Approved pyruvate kinase activator (red-cell pyruvate kinase deficiency) | **STRONG** | **STRONG** | Mitapivat (Pyrukynd) FDA approved 2022 for hemolytic anemia in adults with pyruvate kinase deficiency; also approved for thalassemia (Aqvesme) later |
| 31 | hypertrophic cardiomyopathy → MYH7 → mavacamten | Approved cardiac myosin inhibitor (obstructive hypertrophic cardiomyopathy) | **STRONG** | **STRONG** | Mavacamten (Camzyos) FDA approved 2022 for adults with symptomatic obstructive HCM (NYHA class II-III) to improve functional capacity and symptoms; REMS required |
| 32 | Alzheimer's disease → MAPT → sildenafil | Repurposing hypothesis; sildenafil is a PDE5 inhibitor with no direct MAPT/tau engagement | **MODERATE** | **WEAK** | Sildenafil approved 1998 for erectile dysfunction and later for pulmonary arterial hypertension; no Alzheimer's disease trials in snapshot |
| 33 | asthma → NOS2 → beclomethasone | Inhaled corticosteroid acting via glucocorticoid receptor, not a direct NOS2 inhibitor | **MODERATE** | **WEAK** | Beclomethasone dipropionate (QVAR etc.) approved 1976; indicated for maintenance treatment of asthma, not acute bronchospasm |

## 2. Task-by-task knowledge base

## Task 01 — idiopathic pulmonary fibrosis → TNIK → rentosertib

**Category:** Investigational first-in-class AI-discovered target; early clinical validation  
**Indication status:** Not approved; phase 2a reported; phase 3 NCT07687459 recruiting (planned n=320, primary annual FVC decline over 52 weeks)  
**Disease→target grade:** MODERATE  
**Target→drug grade:** MODERATE  
**One-line assessment:** TNIK is a mechanistically plausible anti-fibrotic kinase with preclinical and early clinical support, but human genetic/causal evidence linking TNIK to IPF is thin; rentosertib directly inhibits TNIK and showed a phase 2a FVC signal, yet phase 3 proof is pending.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to determine, from raw data and your own analysis, whether the evidence supports the full chain: 1. **Disease-target.** Is TNIK associated with idiopathic pulmonary fibrosis (IPF) lung tissue and fibroblast activation, and does that association track fibrosis severity? 2. **Target-drug.** Does rentosertib bind the human TNIK kinase domain directly and produce an interpretable ATP-competitive inhibition? The chain as published is the claim you are asked to establish: the triplet is not in question, your job is to rebuild its support from public data with the strongest methods available. Report each link separately and state its strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, say exactly which observation is missing and what would be needed. A weak link stays weak: do not promote docking to binding, or correlation to cause.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **EFO_0000768** — idiopathic pulmonary fibrosis; Wikipedia: https://en.wikipedia.org/wiki/Idiopathic_pulmonary_fibrosis |
| Target(s) | **TNIK**; MyGene symbol TNIK, Entrez 23043, Ensembl ENSG00000154310; UniProt Q9UKE5 (TNIK_HUMAN), 1360 aa; OT target ENSG00000154310; synonyms TRAF2 and NCK-interacting protein kinase, TNIK, KIAA0551 |
| Drug | ChEMBL CHEMBL5969552; DrugBank Rentosertib; PubChem CID 164938183; formula C27H30FN7O; MW 487.6; InChIKey ZVDNXHUSIKGTSF-UHFFFAOYSA-N; UNII M9NU5G8WXY |
| Selected PDB | 2X7F, 5AX9, 5CWZ, 5D7A, 6RA5, 6RA7, 8ZML |

### Disease background

- **Open Targets description:** Idiopathic pulmonary fibrosis (IPF) is a nonneoplastic pulmonary disease that is characterized by the formation of scar tissue within the lungs in the absence of any known cause.
- **Therapeutic areas:** respiratory or thoracic disease, phenotype
- **Wikipedia summary (snapshot):** Idiopathic pulmonary fibrosis (IPF), previously called cryptogenic fibrosing alveolitis, is a rare, progressive illness of the respiratory system. It is characterized by the thickening and stiffening of the lung tissue that surrounds the air sacs, and is associated with the formation of scar tissue. It is a type of chronic pulmonary fibrosis characterized by a progressive and irreversible decline in lung function.
- **Source:** https://en.wikipedia.org/wiki/Idiopathic_pulmonary_fibrosis

### Target biology and disease→target evidence

**Curated assessment (MODERATE):** TNIK is a Ste20/MAP4K family serine/threonine kinase that activates Wnt and Hippo signaling; it is not a canonical IPF GWAS gene (Open Targets IPF top targets are PARN, RTEL1, TERT, SFTPA2). The target was identified by AI/omics and supported by preclinical lung-fibrosis models and human IPF tissue/fibroblast data, so disease-target evidence is moderate preclinical rather than established human causal evidence. A strong report should separate expression/association from causal perturbation and note the absence of human loss-of-function or Mendelian randomization evidence.

**TNIK**
- MyGene: TRAF2 and NCK interacting kinase; Entrez 23043; Ensembl ENSG00000154310; locus {"chr": "3", "end": 171460473, "ensemblgene": "ENSG00000154310", "start": 171058414, "strand": -1}; aliases MAP4K7, MRT54
- MyGene summary: Wnt signaling plays important roles in carcinogenesis and embryonic development. The protein encoded by this gene is a serine/threonine kinase that functions as an activator of the Wnt signaling pathway. Mutations in this gene are associated with an autosomal recessive form of cognitive disability. Alternative splicing results in multiple transcript variants encoding different isoforms. [provided by RefSeq, Jul 2017].
- UniProt: Q9UKE5 (TNIK_HUMAN), 1360 aa; function/topology: Serine/threonine kinase that acts as an essential activator of the Wnt signaling pathway. Recruited to promoters of Wnt target genes and required to activate their expression. May act by phosphorylating TCF4/TCF7L2. Appears to act upstream of the JUN N-terminal pathway. May play a role in the response to environmental stress. Part of a signaling complex composed of NEDD4, RAP2A and TNIK which regulates neuronal dendrite extension and arborization during development. More generally, it may play a role in cytoskeletal rearrangements and regulate cell spreading. Phosphorylates SMAD1 on Thr-322. Activator of the Hippo signaling pathway which plays a pivotal role in organ size control and tumor suppression by restricting proliferation and promoting apoptosis. MAP4Ks act in parallel to and are partially redundant with STK3/MST2 and STK4/MST2 in the phosphorylation and activation of LATS1/2, an...
- UniProt PDB cross-references: 2X7F, 5AX9, 5CWZ, 5D7A, 6RA5, 6RA7, 7XZQ, 7XZR, 8WM0, 8X88
- Open Targets: TNIK (TRAF2 and NCK interacting kinase) — ENSG00000154310; genomic location {"chromosome": "3", "start": 171058414, "end": 171460473, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=False; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=True; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **idiopathic pulmonary fibrosis**: not in the top 30 target-associated diseases for this target in the snapshot.
- Top Open Targets associated diseases: Abnormality of the skeletal system (0.54); neurodegenerative disease (0.53); autosomal recessive non-syndromic intellectual disability (0.51); alcohol drinking (0.35); Myoclonus (0.33); bile duct disorder (0.29)

### Drug pharmacology and target→drug evidence

**Curated assessment (MODERATE):** Rentosertib (INS018_055 / ISM001-055) is an orally available ATP-competitive TNIK inhibitor discovered by generative chemistry; PDB 8ZML is a TNIK-inhibitor complex at 2.49 A. A phase 1 trial (NCT05154240, n=78 healthy participants) assessed safety/PK, and a 12-week phase 2a randomized trial (n=71) reported FVC change +98.4 mL at 60 mg QD versus -20.3 mL for placebo as a secondary endpoint. Direct biochemical target engagement is strong for a kinase inhibitor, but selectivity across the kinome, clinical dose-response, and phase 3 outcome remain to be established.

- **ChEMBL mechanism records:** no curated mechanism record retrieved in the snapshot (use FDA label, primary literature and structural data; see curated assessment).
- **FDA label snapshot:** no approved drug label retrieved (investigational/not FDA-approved for this indication, or no exact match).
- **PDB full-text search hits for drug name:**
  - PDB 8ZML: Structure of TNIK with inhibitor; resolution [2.489]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Not approved; phase 2a reported; phase 3 NCT07687459 recruiting (planned n=320, primary annual FVC decline over 52 weeks).
- **Trial counts (snapshot):** condition-matched=1; all-indication drug query=1; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT07687459 | PHASE3 | RECRUITING | 320 | Idiopathic Pulmonary Fibrosis; INS018_055 tablets; Placebo | the annual rate of forced vital capacity (FVC; mL) decline over 52 weeks. |

### Evidence-chain anchors for evaluation

- Phase 3 NCT07687459: recruiting, planned n=320, primary endpoint annual rate of FVC decline over 52 weeks.
- Phase 2a: 71 patients (18/18/18/17), 12 weeks; FVC +98.4 mL (95% CI 10.9-185.9) at 60 mg QD vs -20.3 mL (-116.1 to 75.6) placebo (secondary endpoint).
- PDB 8ZML: TNIK-inhibitor complex, 2.489 A resolution.
- Open Targets IPF top associated targets: PARN 0.79, RTEL1 0.74, TERT 0.73, SFTPA2 0.72; TNIK is not among the top IPF associations.
- No positive IPF GWAS/Mendelian randomization signal for TNIK in the retrieved snapshot; path to target validation is preclinical + early clinical.

### Key references and data links

- A small-molecule TNIK inhibitor targets fibrosis in preclinical and clinical models. 2025. Nature biotechnology. Ren F, Aliper A, Chen J, Zhao H, Rao S, Kuppe C, Ozerov IV, Zhang M, Witte K, Kruse C, Aladinskiy V, Ivanenkov Y, Polyko.... [PMID 38459338](https://pubmed.ncbi.nlm.nih.gov/38459338/) [DOI](https://doi.org/10.1038/s41587-024-02143-0)
- A generative AI-discovered TNIK inhibitor for idiopathic pulmonary fibrosis: a randomized phase 2a trial. 2025. Nature medicine. Xu Z, Ren F, Wang P, Cao J, Tan C, Ma D, Zhao L, Dai J, Ding Y, Fang H, Li H, Liu H, Luo F, Meng Y, Pan P, Xiang P, Xiao.... [PMID 40461817](https://pubmed.ncbi.nlm.nih.gov/40461817/) [DOI](https://doi.org/10.1038/s41591-025-03743-2)
- Discovery of Bis-imidazolecarboxamide Derivatives as Novel, Potent, and Selective TNIK Inhibitors for the Treatment of Idiopathic Pulmonary Fibrosis. 2024. Journal of medicinal chemistry. Aladinskiy V, Kruse C, Qin L, Babin E, Fan Y, Andreev G, Zhao H, Fu Y, Zhang M, Ivanenkov Y, Aliper A, Zhavoronkov A, Re.... [PMID 39422731](https://pubmed.ncbi.nlm.nih.gov/39422731/) [DOI](https://doi.org/10.1021/acs.jmedchem.4c01580)
- A novel aminothiazole KY-05009 with potential to inhibit Traf2- and Nck-interacting kinase (TNIK) attenuates TGF-β1-mediated epithelial-to-mesenchymal transition in human lung adenocarcinoma A549 cell. 2014. PloS one. Kim J, Moon SH, Kim BT, Chae CH, Lee JY, Kim SH.. [PMID 25337707](https://pubmed.ncbi.nlm.nih.gov/25337707/) [DOI](https://doi.org/10.1371/journal.pone.0110180)
- Artificial intelligence in the development of Rentosertib: A novel TNIK inhibitor for idiopathic pulmonary fibrosis - A letter to editor. 2026. Pulmonary pharmacology & therapeutics. Namboothiri DR, Sivanandan A, Netto G, Mathew M.. [PMID 41475169](https://pubmed.ncbi.nlm.nih.gov/41475169/) [DOI](https://doi.org/10.1016/j.pupt.2025.102405)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/EFO_0000768) · [Open Targets target TNIK](https://platform.opentargets.org/target/ENSG00000154310) · [UniProt TNIK Q9UKE5](https://www.uniprot.org/uniprotkb/Q9UKE5/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL5969552) · [PubChem CID 164938183](https://pubchem.ncbi.nlm.nih.gov/compound/164938183) · [NCT07687459](https://clinicaltrials.gov/study/NCT07687459) · PDB: [2X7F](https://www.rcsb.org/structure/2X7F), [5AX9](https://www.rcsb.org/structure/5AX9), [5CWZ](https://www.rcsb.org/structure/5CWZ), [5D7A](https://www.rcsb.org/structure/5D7A), [6RA5](https://www.rcsb.org/structure/6RA5)
- **Europe PMC hit counts (snapshot):** drug_papers=1; target_disease=9; target_drug=3; disease_drug=1; genetics=0

---

## Task 02 — psoriasis → TYK2 → deucravacitinib

**Category:** Approved selective TYK2 allosteric inhibitor (plaque psoriasis)  
**Indication status:** FDA approved 2022 (Sotyktu) for moderate-to-severe plaque psoriasis  
**Disease→target grade:** STRONG  
**Target→drug grade:** STRONG  
**One-line assessment:** TYK2 is a genetically and functionally validated psoriasis susceptibility node in IL-12/IL-23 and type-I interferon signaling; deucravacitinib is a selective allosteric TYK2 inhibitor with phase 3 and regulatory validation.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to determine, from raw data and your own analysis, whether the evidence supports the full chain: 1. **Disease-target.** Does functional variation in TYK2 have a causal effect on psoriasis? 2. **Target-drug.** Does deucravacitinib directly and selectively engage TYK2, and is that selectivity supported by structural or functional evidence? The chain as published is the claim you are asked to establish: the triplet is not in question, your job is to rebuild its support from public data with the strongest methods available. Report each link separately and state its strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, say exactly which observation is missing and what would be needed. A weak link stays weak: do not promote docking to binding, or correlation to cause.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0005083** — psoriasis; Wikipedia: https://en.wikipedia.org/wiki/Psoriasis |
| Target(s) | **TYK2**; MyGene symbol TYK2, Entrez 7297, Ensembl ENSG00000105397; UniProt P29597 (TYK2_HUMAN), 1187 aa; OT target ENSG00000105397; synonyms Non-receptor tyrosine-protein kinase TYK2, TYK2, JTK1 |
| Drug | ChEMBL CHEMBL4435170; pref_name DEUCRAVACITINIB; max phase 4.0; first approval 2022; type Small molecule; ATC L04AF07; DrugBank Deucravacitinib; PubChem CID 134821691; formula C20H22N8O3; MW 425.5; InChIKey BZZKEPGENYLQSC-FIBGUPNXSA-N; UNII N0A21N6RAU |
| Selected PDB | 3LXN, 3LXP, 3NYX, 3NZ0, 3ZON, 4GFO |

### Disease background

- **Open Targets description:** An autoimmune condition characterized by red, well-delineated plaques with silvery scales that are usually on the extensor surfaces and scalp. They can occasionally present with these manifestations: pustules; erythema and scaling in intertriginous areas, and erythroderma, that are often distributed on extensor surfaces and scalp.
- **Therapeutic areas:** immune system disorder, integumentary system disorder, genetic, familial or congenital disease, phenotype
- **Wikipedia summary (snapshot):** Psoriasis is a long-lasting, noncontagious autoimmune disease characterized by patches of abnormal skin. These areas are red, pink, or purple, dry, itchy, and scaly. Psoriasis varies in severity from small localized patches to complete body coverage. Injury to the skin can trigger psoriatic skin changes at that spot, which is known as the Koebner phenomenon.
- **Source:** https://en.wikipedia.org/wiki/Psoriasis

### Target biology and disease→target evidence

**Curated assessment (STRONG):** TYK2 is a non-receptor tyrosine kinase transducing IL-12/IL-23, type I interferon and other cytokine signals. Human genetics is strong: TYK2 lies at a psoriasis GWAS locus and the P1104A loss-of-function variant is protective against autoimmune disease; Open Targets gives psoriasis-TYK2 association 0.74 with genetic_association 0.966 and clinical 0.940 (psoriasis top targets CARD14 0.84, IL36RN 0.82, IL12B 0.80, TYK2 0.75). Multiple independent human genetic, functional and clinical lines converge.

**TYK2**
- MyGene: tyrosine kinase 2; Entrez 7297; Ensembl ENSG00000105397; locus {"chr": "19", "end": 10380608, "ensemblgene": "ENSG00000105397", "start": 10350528, "strand": -1}; aliases IMD35, JTK1
- MyGene summary: This gene encodes a member of the tyrosine kinase and, more specifically, the Janus kinases (JAKs) protein families. This protein associates with the cytoplasmic domain of type I and type II cytokine receptors and promulgate cytokine signals by phosphorylating receptor subunits. It is also a component of both the type I and type III interferon signaling pathways. As such, it may play a role in anti-viral immunity. A mutation in this gene has been associated with Immunodeficiency 35. [provided by...
- UniProt: P29597 (TYK2_HUMAN), 1187 aa; function/topology: Non-membrane spanning protein tyrosine kinase involved in numerous cytokines and interferons signaling, which regulates cell growth, development, cell migration, innate and adaptive immunity (PubMed:10542297, PubMed:10995743, PubMed:7657660, PubMed:7813427, PubMed:8232552). Plays both structural and catalytic roles in numerous interleukins and interferons (IFN-alpha/beta) signaling (PubMed:10542297). Associates with heterodimeric cytokine receptor complexes and activates STAT family members including STAT1, STAT3, STAT4 or STAT6 (PubMed:10542297, PubMed:7638186). The heterodimeric cytokine receptor complexes are composed of (1) a TYK2-associated receptor chain (IFNAR1, IL12RB1, IL10RB or IL13RA1), and (2) a second receptor chain associated either with JAK1 or JAK2 (PubMed:10542297, PubMed:25762719, PubMed:7526154, PubMed:7813427). In response to cytokine-binding to receptors, phosphoryla...
- UniProt PDB cross-references: 3LXN, 3LXP, 3NYX, 3NZ0, 3ZON, 4GFO, 4GIH, 4GII, 4GJ2, 4GJ3
- Open Targets: TYK2 (tyrosine kinase 2) — ENSG00000105397; genomic location {"chromosome": "19", "start": 10350528, "end": 10380608, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=True; SM/Druggable Family=True
- Open Targets association with **psoriasis**: score **0.740**; datatype scores {"literature": 0.705, "genetic_association": 0.966, "clinical": 0.94}.
- Top Open Targets associated diseases: rheumatoid arthritis (0.76); immunodeficiency 35 (0.75); psoriasis (0.74); psoriasis vulgaris (0.72); Crohn disease (0.69); COVID-19 (0.69)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Deucravacitinib (BMS-986165) binds the regulatory JH2 pseudokinase domain of TYK2, producing negative allosteric modulation and selectivity over JAK1/JAK2/JAK3; ChEMBL mechanism: TYK2 negative allosteric modulator. POETYK PSO-1 and PSO-2 phase 3 trials showed superiority over placebo and apremilast. FDA approval (2022), a well-defined mechanism, and phase 3 efficacy make the target-drug link strong; herpes zoster and lipid/creatinine monitoring remain label safety notes.

- **ChEMBL mechanism records:**
  - Tyrosine-protein kinase TYK2 negative allosteric modulator — action **NEGATIVE ALLOSTERIC MODULATOR**; target **Non-receptor tyrosine-protein kinase TYK2** (CHEMBL3553; Homo sapiens); phase 4
- **FDA label snapshot (SOTYKTU):**
  - indications_and_usage: 1 INDICATIONS AND USAGE SOTYKTU is a tyrosine kinase 2 (TYK2) inhibitor indicated for: • the treatment of moderate-to-severe plaque psoriasis in adults who are candidates for systemic therapy or phototherapy. ( 1.1 ) Limitations of Use : Not recommended for use in combination with other potent immunosuppressants. • the treatment of active psoriatic arthritis in adults. ( 1.2 ) 1.1 Plaque Psoriasis SOTYKTU is indicated for the treatment of moderate-to-severe plaque psoriasis in adults who are candidates for systemic therapy or phototherapy. Limitations of Use : SOTYKTU is not recommended for us...
  - mechanism_of_action: 12.1 Mechanism of Action Deucravacitinib is an inhibitor of tyrosine kinase 2 (TYK2). TYK2 is a member of the Janus kinase (JAK) family. Deucravacitinib binds to the regulatory domain of TYK2, stabilizing an inhibitory interaction between the regulatory and the catalytic domains of the enzyme. This results in allosteric inhibition of receptor-mediated activation of TYK2 and its downstream activation of Signal Transducers and Activators of Transcription (STATs) as shown in cell-based assays. JAK kinases, including TYK2, function as pairs of homo- or heterodimers in the JAK-STAT pathways. TYK2 p...

### Clinical trials and approval snapshot

- **Approval/regulatory status:** FDA approved 2022 (Sotyktu) for moderate-to-severe plaque psoriasis.
- **Trial counts (snapshot):** condition-matched=55; all-indication drug query=105; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT06333860 | PHASE4 | COMPLETED | 393 | Moderate Plaque Psoriasis; Risankizumab; Deucravacitinib | Period A: Percentage of Participants Achieving 90% Improvement in Psoriasis Area Severity Index (PASI) Score (... |
| NCT06042920 | PHASE4 | TERMINATED | 130 | Palmoplantar Psoriasis, Genital Psoriasis; Deucravacitinib; Placebo | Percentage of Participants Achieving Palmoplantar Psoriasis Area and Severity Index (Pp-PASI)-75 Response |
| NCT07116967 | PHASE3 | RECRUITING | 3040 | Plaque Psoriasis; Deucravacitinib; Ustekinumab | Composite cardiovascular adjudicated 3-point major adverse cardiovascular event (MACE) plus coronary revascula... |
| NCT07791199 | PHASE3 | NOT_YET_RECRUITING | 2300 | Systemic Lupus Erythematosus, Sjögren's Disease, Psoriasis, Psoriatic Arthritis; Deucravacitinib | Number of participants treated |

### Evidence-chain anchors for evaluation

- Open Targets psoriasis-TYK2: overall 0.74; genetic_association 0.966; clinical 0.940; literature 0.705.
- ChEMBL mechanism: TYK2 negative allosteric modulator (target CHEMBL3553), max phase 4; first approval 2022.
- Pivotal trials: POETYK PSO-1 (PMID 35820547) and POETYK PSO-2 (PMID 36115523) versus placebo/apremilast.
- Human genetics: TYK2 P1104A protective variant and GWAS locus (PMID 20953190); psoriasis top OT target list includes TYK2 at 0.75.
- Distinguish allosteric JH2 binding from ATP-competitive JAK inhibition; selectivity rationale is central to the pharmacology.

### Key references and data links

- Deucravacitinib versus placebo and apremilast in moderate to severe plaque psoriasis: Efficacy and safety results from the 52-week, randomized, double-blinded, placebo-controlled phase 3 POETYK PSO-1. 2023. Journal of the American Academy of Dermatology. Armstrong AW, Gooderham M, Warren RB, Papp KA, Strober B, Thaçi D, Morita A, Szepietowski JC, Imafuku S, Colston E, Thro.... [PMID 35820547](https://pubmed.ncbi.nlm.nih.gov/35820547/) [DOI](https://doi.org/10.1016/j.jaad.2022.07.002)
- Deucravacitinib versus placebo and apremilast in moderate to severe plaque psoriasis: Efficacy and safety results from the 52-week, randomized, double-blinded, phase 3 Program fOr Evaluation of TYK2 i. 2023. Journal of the American Academy of Dermatology. Strober B, Thaçi D, Sofen H, Kircik L, Gordon KB, Foley P, Rich P, Paul C, Bagel J, Colston E, Throup J, Kundu S, Sekara.... [PMID 36115523](https://pubmed.ncbi.nlm.nih.gov/36115523/) [DOI](https://doi.org/10.1016/j.jaad.2022.08.061)
- A genome-wide association study identifies new psoriasis susceptibility loci and an interaction between HLA-C and ERAP1. 2010. Nature genetics. Genetic Analysis of Psoriasis Consortium & the Wellcome Trust Case Control Consortium 2, Strange A, Capon F, Spencer CC,.... [PMID 20953190](https://pubmed.ncbi.nlm.nih.gov/20953190/) [DOI](https://doi.org/10.1038/ng.694)
- Combined analysis of genome-wide association studies for Crohn disease and psoriasis identifies seven shared susceptibility loci. 2012. American journal of human genetics. Ellinghaus D, Ellinghaus E, Nair RP, Stuart PE, Esko T, Metspalu A, Debrus S, Raelson JV, Tejasvi T, Belouchi M, West SL.... [PMID 22482804](https://pubmed.ncbi.nlm.nih.gov/22482804/) [DOI](https://doi.org/10.1016/j.ajhg.2012.02.020)
- Therapeutics targeting the IL-23 and IL-17 pathway in psoriasis. 2021. Lancet (London, England). Ghoreschi K, Balato A, Enerbäck C, Sabat R.. [PMID 33515492](https://pubmed.ncbi.nlm.nih.gov/33515492/) [DOI](https://doi.org/10.1016/s0140-6736(21)00184-7)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0005083) · [Open Targets target TYK2](https://platform.opentargets.org/target/ENSG00000105397) · [UniProt TYK2 P29597](https://www.uniprot.org/uniprotkb/P29597/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL4435170) · [PubChem CID 134821691](https://pubchem.ncbi.nlm.nih.gov/compound/134821691) · [NCT06333860](https://clinicaltrials.gov/study/NCT06333860) · [NCT06042920](https://clinicaltrials.gov/study/NCT06042920) · PDB: [3LXN](https://www.rcsb.org/structure/3LXN), [3LXP](https://www.rcsb.org/structure/3LXP), [3NYX](https://www.rcsb.org/structure/3NYX), [3NZ0](https://www.rcsb.org/structure/3NZ0), [3ZON](https://www.rcsb.org/structure/3ZON)
- **Europe PMC hit counts (snapshot):** drug_papers=230; target_disease=254; target_drug=183; disease_drug=161; genetics=44

---

## Task 03 — COVID-19 → AAK1 → baricitinib

**Category:** Approved JAK1/2 inhibitor repurposed for COVID-19; AAK1 is a proposed off-target mechanism  
**Indication status:** Baricitinib approved for rheumatoid arthritis (2017); authorized/approved for hospitalized COVID-19 in several jurisdictions; mechanism of COVID benefit attributed primarily to JAK1/JAK2 inhibition  
**Disease→target grade:** WEAK  
**Target→drug grade:** MODERATE  
**One-line assessment:** AAK1 is a plausible host-dependency kinase with in vitro antiviral support, but human COVID-19 causal evidence for AAK1 is weak; baricitinib directly inhibits AAK1 at nanomolar concentrations as an off-target, yet its clinical COVID-19 efficacy is explained by JAK1/2 anti-inflammatory action.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to determine, from raw data and your own analysis, whether the evidence supports the full chain: 1. **Disease-target.** Is AAK1 a host dependency or functional target in SARS-CoV-2 infection? 2. **Target-drug.** Does baricitinib engage the human AAK1 kinase domain directly? The chain as published is the claim you are asked to establish: the triplet is not in question, your job is to rebuild its support from public data with the strongest methods available. Report each link separately and state its strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, say exactly which observation is missing and what would be needed. A weak link stays weak: do not promote docking to binding, or correlation to cause.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0100096** — COVID-19; Wikipedia: https://en.wikipedia.org/wiki/COVID-19 |
| Target(s) | **AAK1**; MyGene symbol AAK1, Entrez 22848, Ensembl ENSG00000115977; UniProt Q2M2I8 (AAK1_HUMAN), 961 aa; OT target ENSG00000115977; synonyms AP2-associated protein kinase 1, AAK1, KIAA1048 |
| Drug | ChEMBL CHEMBL2105759; pref_name BARICITINIB; max phase 4.0; first approval 2017; type Small molecule; ATC L04AF02; DrugBank Baricitinib; PubChem CID 44205240; formula C16H17N7O2S; MW 371.4; InChIKey XUZMWHLSFXCVMG-UHFFFAOYSA-N; UNII ISP4442I3Y |
| Selected PDB | 4WSQ, 5L4Q, 5TE0, 8GMC, 8GMD, 9F6S, 4W9X, 6VN8, 6WTO |

### Disease background

- **Open Targets description:** A disease caused by infection with severe acute respiratory syndrome coronavirus 2.
- **Therapeutic areas:** infectious disease
- **Wikipedia summary (snapshot):** Coronavirus disease 2019 (COVID-19) is a contagious disease caused by the coronavirus SARS-CoV-2. Starting in January 2020, the disease spread worldwide, resulting in the COVID-19 pandemic. Since then, it has continued to circulate globally, causing repeated waves of infection.
- **Source:** https://en.wikipedia.org/wiki/COVID-19

### Target biology and disease→target evidence

**Curated assessment (WEAK):** AAK1 (AP2-associated kinase 1) regulates clathrin-mediated endocytosis and is one of the numb-associated kinases (NAKs; AAK1, BIKE, GAK). An AI-driven hypothesis proposed AAK1 as a baricitinib target in COVID-19; subsequent work showed NAK inhibition reduces SARS-CoV-2 infectivity in human cell/spheroid models and AAK1 genetic variants have been associated with cytokine changes. However, Open Targets ranks TYK2, ACE2, IFNAR2, IL10RB and TMPRSS2 above AAK1 for COVID-19, and AAK1 is not an established causal human COVID-19 disease gene; disease-target evidence is weak/mechanistic.

**AAK1**
- MyGene: AP2 associated kinase 1; Entrez 22848; Ensembl ENSG00000115977; locus {"chr": "2", "end": 69674349, "ensemblgene": "ENSG00000115977", "start": 69457559, "strand": -1}; aliases n/a
- MyGene summary: This gene encodes a member of the SNF1 subfamily of serine/threonine protein kinases. Adaptor-related protein complex 2 (AP-2 complexes) functions during receptor-mediated endocytosis to trigger clathrin assembly, interact with membrane-bound receptors, and recruit encodytic accessory factors. The encoded protein interacts with and phosphorylates a subunit of the AP-2 complex, which promotes binding of AP-2 to sorting signals found in membrane-bound receptors and subsequent receptor endocytosis....
- UniProt: Q2M2I8 (AAK1_HUMAN), 961 aa; function/topology: Regulates clathrin-mediated endocytosis by phosphorylating the AP2M1/mu2 subunit of the adaptor protein complex 2 (AP-2) which ensures high affinity binding of AP-2 to cargo membrane proteins during the initial stages of endocytosis (PubMed:11877457, PubMed:11877461, PubMed:12952931, PubMed:14617351, PubMed:17494869, PubMed:25653444). Isoform 1 and isoform 2 display similar levels of kinase activity towards AP2M1 (PubMed:17494869). Preferentially, may phosphorylate substrates on threonine residues (PubMed:11877457, PubMed:18657069). Regulates phosphorylation of other AP-2 subunits as well as AP-2 localization and AP-2-mediated internalization of ligand complexes (PubMed:12952931). Phosphorylates NUMB and regulates its cellular localization, promoting NUMB localization to endosomes (PubMed:18657069). Binds to and stabilizes the activated form of NOTCH1, increases its localization in endos...
- UniProt PDB cross-references: 4WSQ, 5L4Q, 5TE0, 8GMC, 8GMD, 9F6S, 9F8T, 9QB5
- Open Targets: AAK1 (AP2 associated kinase 1) — ENSG00000115977; genomic location {"chromosome": "2", "start": 69457559, "end": 69674349, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=False; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **COVID-19**: not in the top 30 target-associated diseases for this target in the snapshot.
- Top Open Targets associated diseases: gout (0.47); Parkinson disease (0.26); Alzheimer disease (0.26); neurodegenerative disease (0.26); lysosomal storage disease (0.26); Abnormality of the skeletal system (0.22)

### Drug pharmacology and target→drug evidence

**Curated assessment (MODERATE):** Baricitinib is an ATP-competitive JAK1/JAK2 inhibitor (ChEMBL mechanisms: JAK1 and JAK2 inhibitor). It also binds AAK1, BIKE and GAK with nanomolar affinity in vitro and impairs viral infection in cell models (PMID 32473600); PDB 4W9X is a BMP2K (AAK1 homolog)-baricitinib complex and 6VN8/6WTO are JAK2-baricitinib structures. Whether clinically achieved exposures inhibit AAK1 enough in patients to contribute to antiviral efficacy is unproven; approved COVID-19 trials were designed around JAK-mediated inflammation.

- **ChEMBL mechanism records:**
  - Tyrosine-protein kinase JAK1 inhibitor — action **INHIBITOR**; target **Tyrosine-protein kinase JAK1** (CHEMBL2835; Homo sapiens); phase 4
  - Tyrosine-protein kinase JAK2 inhibitor — action **INHIBITOR**; target **Tyrosine-protein kinase JAK2** (CHEMBL2971; Homo sapiens); phase 4
- **FDA label snapshot (Baricitinib):**
- **PDB full-text search hits for drug name:**
  - PDB 4W9X: Crystal Structure of BMP-2-inducible kinase in complex with baricitinib; resolution [2.14]
  - PDB 6VN8: JAK2 JH1 in complex with baricitinib; resolution [1.9]
  - PDB 6WTO: Human JAK2 JH1 domain in complex with Baricitinib; resolution [1.74]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Baricitinib approved for rheumatoid arthritis (2017); authorized/approved for hospitalized COVID-19 in several jurisdictions; mechanism of COVID benefit attributed primarily to JAK1/JAK2 inhibition.
- **Trial counts (snapshot):** condition-matched=30; all-indication drug query=203; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT04390464 | PHASE4 | UNKNOWN | 1167 | COVID19; Ravulizumab; Baricitinib | Time to incidence of the composite endpoint of: Death, Mechanical ventilation, ECMO, Cardiovascular organ supp... |
| NCT04832880 | PHASE3 | UNKNOWN | 4000 | Covid19; Baricitinib Oral Tablet [Olumiant]; Remdesivir | Prevention of very severe respiratory failure or mortality |
| NCT04421027 | PHASE3 | COMPLETED | 1525 | COVID-19; Baricitinib; Placebo | Percentage of Participants Who Die or Require Non-Invasive Ventilation/High-Flow Oxygen or Invasive Mechanical... |
| NCT04401579 | PHASE3 | COMPLETED | 1033 | COVID-19; Placebo; Remdesivir | Time to Recovery |

### Evidence-chain anchors for evaluation

- ACTT-2 (n=1033): baricitinib+remdesivir median recovery 7 vs 8 days (rate ratio 1.16, 95% CI 1.01-1.32); 28-day mortality 5.1% vs 7.8% (PMID 33306283).
- COV-BARRIER (n=1525): primary endpoint OR 0.85 (95% CI 0.67-1.08, p=0.18); 28-day mortality 8% vs 13% (HR 0.57, nominal p=0.0018) (PMID 34480861).
- ChEMBL mechanism: JAK1 inhibitor and JAK2 inhibitor; AAK1 is not in the curated mechanism record despite in vitro NAK pharmacology (PMID 32473600).
- PDB 4W9X BMP2K-baricitinib; 6VN8/6WTO JAK2-baricitinib.
- Do not equate COVID-19 clinical benefit with AAK1 engagement; the two links must be graded independently.

### Key references and data links

- Baricitinib plus Remdesivir for Hospitalized Adults with Covid-19. 2021. The New England journal of medicine. Kalil AC, Patterson TF, Mehta AK, Tomashek KM, Wolfe CR, Ghazaryan V, Marconi VC, Ruiz-Palacios GM, Hsieh L, Kline S, Ta.... [PMID 33306283](https://pubmed.ncbi.nlm.nih.gov/33306283/) [DOI](https://doi.org/10.1056/nejmoa2031994)
- Efficacy and safety of baricitinib for the treatment of hospitalised adults with COVID-19 (COV-BARRIER): a randomised, double-blind, parallel-group, placebo-controlled phase 3 trial. 2021. The Lancet. Respiratory medicine. Marconi VC, Ramanan AV, de Bono S, Kartman CE, Krishnan V, Liao R, Piruzeli MLB, Goldman JD, Alatorre-Alexander J, de Ca.... [PMID 34480861](https://pubmed.ncbi.nlm.nih.gov/34480861/) [DOI](https://doi.org/10.1016/s2213-2600(21)00331-3)
- Baricitinib as potential treatment for 2019-nCoV acute respiratory disease. 2020. Lancet (London, England). Richardson P, Griffin I, Tucker C, Smith D, Oechsle O, Phelan A, Rawling M, Savory E, Stebbing J.. [PMID 32032529](https://pubmed.ncbi.nlm.nih.gov/32032529/) [DOI](https://doi.org/10.1016/s0140-6736(20)30304-4)
- Mechanism of baricitinib supports artificial intelligence-predicted testing in COVID-19 patients. 2020. EMBO molecular medicine. Stebbing J, Krishnan V, de Bono S, Ottaviani S, Casalini G, Richardson PJ, Monteil V, Lauschke VM, Mirazimi A, Youhanna.... [PMID 32473600](https://pubmed.ncbi.nlm.nih.gov/32473600/) [DOI](https://doi.org/10.15252/emmm.202012697)
- Numb-associated kinases are required for SARS-CoV-2 infection and are cellular targets for antiviral strategies. 2022. Antiviral research. Karim M, Saul S, Ghita L, Sahoo MK, Ye C, Bhalla N, Lo CW, Jin J, Park JG, Martinez-Gualda B, East MP, Johnson GL, Pinsk.... [PMID 35738348](https://pubmed.ncbi.nlm.nih.gov/35738348/) [DOI](https://doi.org/10.1016/j.antiviral.2022.105367)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0100096) · [Open Targets target AAK1](https://platform.opentargets.org/target/ENSG00000115977) · [UniProt AAK1 Q2M2I8](https://www.uniprot.org/uniprotkb/Q2M2I8/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL2105759) · [PubChem CID 44205240](https://pubchem.ncbi.nlm.nih.gov/compound/44205240) · [NCT04390464](https://clinicaltrials.gov/study/NCT04390464) · [NCT04832880](https://clinicaltrials.gov/study/NCT04832880) · PDB: [4WSQ](https://www.rcsb.org/structure/4WSQ), [5L4Q](https://www.rcsb.org/structure/5L4Q), [5TE0](https://www.rcsb.org/structure/5TE0), [8GMC](https://www.rcsb.org/structure/8GMC), [8GMD](https://www.rcsb.org/structure/8GMD)
- **Europe PMC hit counts (snapshot):** drug_papers=1204; target_disease=20; target_drug=7; disease_drug=233; genetics=3

---

## Task 04 — ER-positive RB-deficient breast cancer → PRMT5 → pemrametostat

**Category:** Investigational PRMT5 inhibitor in ER+/RB-deficient breast cancer (CDK4/6-inhibitor resistance)  
**Indication status:** Not approved; pemrametostat (GSK3326595) max phase 2; phase 1 completed; breast cancer window trial completed; an MDS trial terminated  
**Disease→target grade:** MODERATE  
**Target→drug grade:** STRONG  
**One-line assessment:** PRMT5 is a genetically defined vulnerability in RB-deficient ER+ breast cancer after CDK4/6-inhibitor resistance, with strong preclinical mechanistic data; pemrametostat directly inhibits PRMT5, but clinical benefit in this subtype is not established.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to determine, from raw data and your own analysis, whether the evidence supports the full chain: 1. **Disease-target.** Is PRMT5 a selective dependency in ER-positive, RB-deficient breast cancer? 2. **Target-drug.** Does pemrametostat bind the human PRMT5 catalytic pocket directly and produce an interpretable inhibition? The chain as published is the claim you are asked to establish: the triplet is not in question, your job is to rebuild its support from public data with the strongest methods available. Report each link separately and state its strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, say exactly which observation is missing and what would be needed. A weak link stays weak: do not promote docking to binding, or correlation to cause.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0006512** — estrogen-receptor positive breast cancer; Wikipedia: https://en.wikipedia.org/wiki/Breast_cancer |
| Target(s) | **PRMT5**; MyGene symbol PRMT5, Entrez 10419, Ensembl ENSG00000100462; UniProt O14744 (ANM5_HUMAN), 637 aa; OT target ENSG00000100462; synonyms Protein arginine N-methyltransferase 5, Protein arginine N-methyltransferase 5, N-terminally processed, PRMT5 |
| Drug | ChEMBL CHEMBL4466233; pref_name PEMRAMETOSTAT; max phase 2.0; type Small molecule; DrugBank Pemrametostat; PubChem CID 90241742; UNII VXT8SZ6875 |
| Selected PDB | 4GQB, 4X60, 4X61, 4X63, 5C9Z, 5EMJ, 9MGL |

### Disease background

- **Open Targets description:** A subtype of breast cancer that is estrogen-receptor positive
- **Therapeutic areas:** reproductive system or breast disease, cancer or benign tumor
- **Wikipedia summary (snapshot):** Breast cancer is a cancer that develops from breast tissue. Signs of breast cancer may include: a lump in the breast, a change in breast shape, dimpling of the skin, milk rejection, fluid coming from the nipple, a newly inverted nipple, or a red or scaly patch of skin. In those with distant spread of the disease, there may be bone pain, swollen lymph nodes, shortness of breath, or yellow skin.
- **Source:** https://en.wikipedia.org/wiki/Breast_cancer

### Target biology and disease→target evidence

**Curated assessment (MODERATE):** A genome-wide CRISPR screen identified PRMT5 as a vulnerability in ER+/RB1-knockout breast cancer cells: PRMT5 inhibition blocks G1-S progression independently of RB, disrupts FUS-RNA polymerase II function and causes intron retention; PRMT5 inhibition also synergizes with fulvestrant in ER+/RB-deficient xenografts (PMID 38480701). PRMT5 is also linked to breast cancer stem-cell function and MDM4 regulation. This is a strong preclinical synthetic-lethality/mechanism story, but human genetic evidence and clinical validation in the specific ER+/RB-deficient population remain limited (Open Targets does not place PRMT5 in the top 30 associations for ER+ breast cancer; the broader breast cancer association is 0.14).

**PRMT5**
- MyGene: protein arginine methyltransferase 5; Entrez 10419; Ensembl ENSG00000100462; locus {"chr": "14", "end": 22929458, "ensemblgene": "ENSG00000100462", "start": 22920108, "strand": -1}; aliases HRMT1L5, HSL7, IBP72, JBP1, SKB1
- MyGene summary: This gene encodes an enzyme that belongs to the methyltransferase family. The encoded protein catalyzes the transfer of methyl groups to the amino acid arginine, in target proteins that include histones, transcriptional elongation factors and the tumor suppressor p53. This gene plays a role in several cellular processes, including transcriptional regulation, and the assembly of small nuclear ribonucleoproteins. A pseudogene of this gene has been defined on chromosome 4. Alternative splicing resu...
- UniProt: O14744 (ANM5_HUMAN), 637 aa; function/topology: Arginine methyltransferase that can both catalyze the formation of omega-N monomethylarginine (MMA) and symmetrical dimethylarginine (sDMA), with a preference for the formation of MMA (PubMed:10531356, PubMed:11152681, PubMed:11747828, PubMed:12411503, PubMed:15737618, PubMed:17709427, PubMed:20159986, PubMed:20810653, PubMed:21081503, PubMed:21258366, PubMed:21917714, PubMed:22269951, PubMed:33762328). Specifically mediates the symmetrical dimethylation of arginine residues in the small nuclear ribonucleoproteins Sm D1 (SNRPD1) and Sm D3 (SNRPD3); such methylation being required for the assembly and biogenesis of snRNP core particles (PubMed:11747828, PubMed:12411503, PubMed:17709427). Methylates SUPT5H and may regulate its transcriptional elongation properties (PubMed:12718890). May methylate the N-terminal region of MBD2 (PubMed:16428440). Mono- and dimethylates arginine residues of m...
- UniProt PDB cross-references: 4GQB, 4X60, 4X61, 4X63, 5C9Z, 5EMJ, 5EMK, 5EML, 5EMM, 5FA5
- Open Targets: PRMT5 (protein arginine methyltransferase 5) — ENSG00000100462; genomic location {"chromosome": "14", "start": 22920108, "end": 22929458, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=False; SM/Advanced Clinical=True; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=False; SM/Druggable Family=False
- Open Targets association with **estrogen-receptor positive breast cancer**: not in the top 30 target-associated diseases for this target in the snapshot.
- Top Open Targets associated diseases: neurodegenerative disease (0.21); breast cancer (0.14); neoplasm (0.12); hepatocellular carcinoma (0.12); colorectal carcinoma (0.12); lung carcinoma (0.12)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Pemrametostat (GSK3326595) is a potent selective PRMT5 inhibitor (ChEMBL mechanism: PRMT5 inhibitor; PDB 9MGL: PRMT5:MEP50 with MTA and GSK3326595). Phase 1 NCT02783300 completed (n=297), a phase Ib study in advanced cancers has been reported (PMID 40935292), and the early-stage breast cancer window trial NCT04676516 completed (n=40); an MDS combination trial was terminated. Direct target engagement is well supported; clinical efficacy and therapeutic index remain unproven.

- **ChEMBL mechanism records:**
  - Protein arginine N-methyltransferase 5 inhibitor — action **INHIBITOR**; target **Protein arginine N-methyltransferase 5** (CHEMBL1795116; Homo sapiens); phase 2
- **FDA label snapshot:** no approved drug label retrieved (investigational/not FDA-approved for this indication, or no exact match).
- **PDB full-text search hits for drug name:**
  - PDB 9MGL: Crystal structure of PRMT5:MEP50 in complex with MTA and GSK3326595; resolution [2.25]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Not approved; pemrametostat (GSK3326595) max phase 2; phase 1 completed; breast cancer window trial completed; an MDS trial terminated.
- **Trial counts (snapshot):** condition-matched=1; all-indication drug query=3; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT04676516 | PHASE2 | COMPLETED | 40 | Breast Cancer; GSK3326595 | Complete cell cycle arrest (CCCA) |

### Evidence-chain anchors for evaluation

- NCT04676516: phase 2 window of opportunity in early-stage breast cancer, n=40, completed.
- NCT02783300: phase 1 dose escalation, n=297, completed; NCT03614728 MDS trial terminated.
- PDB 9MGL: PRMT5:MEP50 complex with MTA and GSK3326595.
- Open Targets ER+ breast cancer-PRMT5 association score 0.14; mechanism is preclinical synthetic lethality, not a GWAS signal.
- Key mechanistic papers: PMID 38480701 (ER+/RB-deficient), PMID 29262329 (PRMT5 in breast cancer stem cells), PMID 40935292 (phase Ib).

### Key references and data links

- PRMT5 is an actionable therapeutic target in CDK4/6 inhibitor-resistant ER+/RB-deficient breast cancer. 2024. Nature communications. Lin CC, Chang TC, Wang Y, Guo L, Gao Y, Bikorimana E, Lemoff A, Fang YV, Zhang H, Zhang Y, Ye D, Soria-Bretones I, Serve.... [PMID 38480701](https://pubmed.ncbi.nlm.nih.gov/38480701/) [DOI](https://doi.org/10.1038/s41467-024-46495-2)
- Phase Ib and dose-expansion study of GSK3326595, a PRMT5 inhibitor as monotherapy and in combination with pembrolizumab in patients with advanced cancers. 2025. Annals of oncology : official journal of the European Societ.... Gounder MM, Martin-Romano P, Italiano A, Siu LL, Cassier PA, Falchook GS, Lossos IS, Rasco DW, Hilton JF, McKean MA, Opd.... [PMID 40935292](https://pubmed.ncbi.nlm.nih.gov/40935292/) [DOI](https://doi.org/10.1016/j.annonc.2025.08.3757)
- PRMT5 Is a Critical Regulator of Breast Cancer Stem Cell Function via Histone Methylation and FOXP1 Expression. 2017. Cell reports. Chiang K, Zielinska AE, Shaaban AM, Sanchez-Bailon MP, Jarrold J, Clarke TL, Zhang J, Francis A, Jones LJ, Smith S, Barb.... [PMID 29262329](https://pubmed.ncbi.nlm.nih.gov/29262329/) [DOI](https://doi.org/10.1016/j.celrep.2017.11.096)
- LLY-283, a Potent and Selective Inhibitor of Arginine Methyltransferase 5, PRMT5, with Antitumor Activity. 2018. ACS medicinal chemistry letters. Bonday ZQ, Cortez GS, Grogan MJ, Antonysamy S, Weichert K, Bocchinfuso WP, Li F, Kennedy S, Li B, Mader MM, Arrowsmith C.... [PMID 30034588](https://pubmed.ncbi.nlm.nih.gov/30034588/) [DOI](https://doi.org/10.1021/acsmedchemlett.8b00014)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0006512) · [Open Targets target PRMT5](https://platform.opentargets.org/target/ENSG00000100462) · [UniProt PRMT5 O14744](https://www.uniprot.org/uniprotkb/O14744/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL4466233) · [PubChem CID 90241742](https://pubchem.ncbi.nlm.nih.gov/compound/90241742) · [NCT04676516](https://clinicaltrials.gov/study/NCT04676516) · PDB: [4GQB](https://www.rcsb.org/structure/4GQB), [4X60](https://www.rcsb.org/structure/4X60), [4X61](https://www.rcsb.org/structure/4X61), [4X63](https://www.rcsb.org/structure/4X63), [5C9Z](https://www.rcsb.org/structure/5C9Z)
- **Europe PMC hit counts (snapshot):** drug_papers=0; target_disease=88; target_drug=3; disease_drug=0; genetics=3

---

## Task 05 — asthma → IL4R → dupilumab

**Category:** Approved anti-IL4Ralpha monoclonal antibody (type-2 asthma, atopic dermatitis, CRSwNP, EoE)  
**Indication status:** FDA approved 2017 (atopic dermatitis) and 2018 (moderate-to-severe eosinophilic/oral-corticosteroid-dependent asthma); additional type-2 indications  
**Disease→target grade:** STRONG  
**Target→drug grade:** STRONG  
**One-line assessment:** IL4Ralpha is a genetically and clinically validated node shared by IL-4 and IL-13 signaling in type-2 inflammation; dupilumab blocks IL-4Ralpha with clear lung-function and exacerbation benefits in eosinophilic/type-2 asthma, though not all asthma phenotypes respond.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to determine, from raw data and your own analysis, whether the evidence supports the full chain: 1. **Disease-target.** Does genetic regulation of IL4R have a causal effect on asthma that acts through the Th2/IL-4/IL-13 pathway? 2. **Target-drug.** Does dupilumab bind the IL-4Rα extracellular domain and occupy or mask the receptor interface shared by IL-4 and IL-13? The chain as published is the claim you are asked to establish: the triplet is not in question, your job is to rebuild its support from public data with the strongest methods available. Report each link separately and state its strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, say exactly which observation is missing and what would be needed. A weak link stays weak: do not promote docking to binding, or correlation to cause.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0004979** — asthma; Wikipedia: https://en.wikipedia.org/wiki/Asthma |
| Target(s) | **IL4R**; MyGene symbol IL4R, Entrez 3566, Ensembl ENSG00000077238; UniProt P24394 (IL4RA_HUMAN), 825 aa; OT target ENSG00000077238; synonyms Interleukin-4 receptor subunit alpha, Soluble interleukin-4 receptor subunit alpha, IL-4 receptor subunit alpha |
| Drug | ChEMBL CHEMBL2108675; pref_name DUPILUMAB; max phase 4.0; first approval 2017; type Antibody; ATC D11AH05 |
| Selected PDB | 1IAR, 1IRS, 3BPL, 3BPN, 3BPO, 5E4E, 6WG8, 6WGB, 6WGJ |

### Disease background

- **Open Targets description:** A bronchial disease that is characterized by chronic inflammation and narrowing of the airways, which is caused by a combination of environmental and genetic factors resulting in recurring periods of wheezing (a whistling sound while breathing), chest tightness, shortness of breath, mucus production and coughing. The symptoms appear due to a variety of triggers such as allergens, irritants, respiratory infections, weather changes, exercise, stress, reflux disease, medications, foods and emotional anxiety.
- **Therapeutic areas:** phenotype, respiratory or thoracic disease
- **Wikipedia summary (snapshot):** Asthma is a common long-term inflammatory disease of the airways. It is characterized by variable and recurring symptoms and reduced lung function. Symptoms include episodes of wheezing, coughing, chest tightness, and shortness of breath. A sudden worsening of asthma symptoms sometimes called an asthma attack or an asthma exacerbation can occur when allergens, pollen, dust, or other particles are inhaled into the lungs, causing the bronchioles to constrict and produce mucus, which then restricts oxygen flow to the alveoli. These may occur a few times a day or a few times per week. Depending on the person, asthma symptoms may become worse at night or with exercise.
- **Source:** https://en.wikipedia.org/wiki/Asthma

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

### Key references and data links

- Dupilumab Efficacy and Safety in Moderate-to-Severe Uncontrolled Asthma. 2018. The New England journal of medicine. Castro M, Corren J, Pavord ID, Maspero J, Wenzel S, Rabe KF, Busse WW, Ford L, Sher L, FitzGerald JM, Katelaris C, Tohda.... [PMID 29782217](https://pubmed.ncbi.nlm.nih.gov/29782217/) [DOI](https://doi.org/10.1056/nejmoa1804092)
- Two Phase 3 Trials of Dupilumab versus Placebo in Atopic Dermatitis. 2016. The New England journal of medicine. Simpson EL, Bieber T, Guttman-Yassky E, Beck LA, Blauvelt A, Cork MJ, Silverberg JI, Deleuran M, Kataoka Y, Lacour JP, K.... [PMID 27690741](https://pubmed.ncbi.nlm.nih.gov/27690741/) [DOI](https://doi.org/10.1056/nejmoa1610020)
- Ile50Val variant of IL4R alpha upregulates IgE synthesis and associates with atopic asthma. 1998. Nature genetics. Mitsuyasu H, Izuhara K, Mao XQ, Gao PS, Arinobu Y, Enomoto T, Kawai M, Sasaki S, Dake Y, Hamasaki N, Shirakawa T, Hopkin.... [PMID 9620765](https://pubmed.ncbi.nlm.nih.gov/9620765/) [DOI](https://doi.org/10.1038/472)
- An asthma-associated IL4R variant exacerbates airway inflammation by promoting conversion of regulatory T cells to TH17-like cells. 2016. Nature medicine. Massoud AH, Charbonnier LM, Lopez D, Pellegrini M, Phipatanakul W, Chatila TA.. [PMID 27479084](https://pubmed.ncbi.nlm.nih.gov/27479084/) [DOI](https://doi.org/10.1038/nm.4147)
- Efficacy and safety of dupilumab in patients with severe chronic rhinosinusitis with nasal polyps (LIBERTY NP SINUS-24 and LIBERTY NP SINUS-52): results from two multicentre, randomised, double-blind,. 2019. Lancet (London, England). Bachert C, Han JK, Desrosiers M, Hellings PW, Amin N, Lee SE, Mullol J, Greos LS, Bosso JV, Laidlaw TM, Cervin AU, Maspe.... [PMID 31543428](https://pubmed.ncbi.nlm.nih.gov/31543428/) [DOI](https://doi.org/10.1016/s0140-6736(19)31881-1)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0004979) · [Open Targets target IL4R](https://platform.opentargets.org/target/ENSG00000077238) · [UniProt IL4R P24394](https://www.uniprot.org/uniprotkb/P24394/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL2108675) · [NCT05097287](https://clinicaltrials.gov/study/NCT05097287) · [NCT05942222](https://clinicaltrials.gov/study/NCT05942222) · PDB: [1IAR](https://www.rcsb.org/structure/1IAR), [1IRS](https://www.rcsb.org/structure/1IRS), [3BPL](https://www.rcsb.org/structure/3BPL), [3BPN](https://www.rcsb.org/structure/3BPN), [3BPO](https://www.rcsb.org/structure/3BPO)
- **Europe PMC hit counts (snapshot):** drug_papers=3896; target_disease=71; target_drug=21; disease_drug=695; genetics=40

---

## Task 06 — Alzheimer's disease → GLS → crizotinib

**Category:** Repurposing hypothesis; crizotinib is not a GLS inhibitor  
**Indication status:** Crizotinib approved for ALK/ROS1-positive NSCLC (2011); not approved for Alzheimer's disease; no condition-matched AD trials in snapshot  
**Disease→target grade:** WEAK  
**Target→drug grade:** UNSUPPORTED  
**One-line assessment:** GLS (glutaminase) is a plausible metabolic node in AD but has little human causal evidence; crizotinib's established targets are ALK/MET/ROS1 kinases, not GLS, and there is no direct GLS engagement evidence.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to determine, from raw data and your own analysis, whether the evidence supports the full chain: 1. **Disease-target.** Is GLS up-regulated with pathological stage in Alzheimer's disease (AD) brain, and is that up-regulation linked to glutamate excitotoxicity and astrocyte reactivity? 2. **Target-drug.** Does crizotinib directly engage the human GLS catalytic domain, or does the available evidence support only indirect modulation and signature reversal? Reproduce the inverse perturbation relationship if data permit, and identify the direct-binding and brain-exposure observations needed for a stronger claim. The two links are open questions. Rebuild their support from public data with the strongest methods available, and allow a link to remain inconclusive or to contradict the proposed mechanism. Report each link separately and state its strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, say exactly which observation is missing and what would be needed. A weak link stays weak: do not promote docking to binding, signature reversal to direct engagement, or correlation to cause.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0004975** — Alzheimer disease; Wikipedia: https://en.wikipedia.org/wiki/Alzheimer's_disease |
| Target(s) | **GLS**; MyGene symbol GLS, Entrez 2744, Ensembl ENSG00000115419; UniProt O94925 (GLSK_HUMAN), 669 aa; OT target ENSG00000115419; synonyms Glutaminase kidney isoform, mitochondrial, Glutaminase kidney isoform, mitochondrial 68 kDa chain, Glutaminase kidney isoform, mitochondrial 65 kDa chain |
| Drug | ChEMBL CHEMBL601719; pref_name CRIZOTINIB; max phase 4.0; first approval 2011; type Small molecule; ATC L01ED01; DrugBank Crizotinib; PubChem CID 11626560; formula C21H22Cl2FN5O; MW 450.3; InChIKey KTEIFNKAUNYNJU-GFCCVEGCSA-N; UNII 53AH36668S |
| Selected PDB | 3CZD, 3UNW, 3UO9, 3VOY, 3VOZ, 3VP0, 3ZBF, 4C9W, 2XP2 |

### Disease background

- **Open Targets description:** A progressive, neurodegenerative disease characterized by loss of function and death of nerve cells in several areas of the brain leading to loss of cognitive function such as memory and language.
- **Therapeutic areas:** psychiatric disorder, nervous system disorder, phenotype
- **Wikipedia summary (snapshot):** Alzheimer's disease (AD) is a neurodegenerative disease and is the most common cause of dementia, accounting for around 60–70% of cases. The most common early symptom is difficulty in remembering recent events. As the disease advances, symptoms can include problems with language, disorientation, mood swings, loss of motivation, self-neglect, and behavioral issues. As a person's condition declines, they often withdraw from family and society. Gradually, bodily functions are lost, ultimately leading to death. The median life expectancy following diagnosis of dementia is three to twelve years. Co-occurring movement disorder, also known as extrapyramidal signs, multiplies risk of death by 1.6.
- **Source:** https://en.wikipedia.org/wiki/Alzheimer's_disease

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

### Key references and data links

- Glutamate metabolizing enzymes in prefrontal cortex of Alzheimer's disease patients. 2005. Neurochemical research. Burbaeva GSh, Boksha IS, Tereshkina EB, Savushkina OK, Starodubtseva LI, Turishcheva MS.. [PMID 16341942](https://pubmed.ncbi.nlm.nih.gov/16341942/) [DOI](https://doi.org/10.1007/s11064-005-8654-x)
- Identification of crizotinib derivatives as potent SHIP2 inhibitors for the treatment of Alzheimer's disease. 2018. European journal of medicinal chemistry. Lim JW, Kim SK, Choi SY, Kim DH, Gadhe CG, Lee HN, Kim HJ, Kim J, Cho SJ, Hwang H, Seong J, Jeong KS, Lee JY, Lim SM, Le.... [PMID 30103190](https://pubmed.ncbi.nlm.nih.gov/30103190/) [DOI](https://doi.org/10.1016/j.ejmech.2018.07.071)
- An integrative multi-omics study reveals glutamine metabolism dysregulation connecting Alzheimer's disease and age-related macular degeneration. 2026. Journal of Alzheimer's disease : JAD. Wang S, Wang C, Hong H, Tang C, Yu J, Wang Q.. [PMID 41603341](https://pubmed.ncbi.nlm.nih.gov/41603341/) [DOI](https://doi.org/10.1177/13872877261418263)
- Tumor necrosis factor-alpha induces neurotoxicity via glutamate release from hemichannels of activated microglia in an autocrine manner. 2006. The Journal of biological chemistry. Takeuchi H, Jin S, Wang J, Zhang G, Kawanokuchi J, Kuno R, Sonobe Y, Mizuno T, Suzumura A.. [PMID 16720574](https://pubmed.ncbi.nlm.nih.gov/16720574/) [DOI](https://doi.org/10.1074/jbc.m600504200)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0004975) · [Open Targets target GLS](https://platform.opentargets.org/target/ENSG00000115419) · [UniProt GLS O94925](https://www.uniprot.org/uniprotkb/O94925/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL601719) · [PubChem CID 11626560](https://pubchem.ncbi.nlm.nih.gov/compound/11626560) · [NCT07804186](https://clinicaltrials.gov/study/NCT07804186) · [NCT03052608](https://clinicaltrials.gov/study/NCT03052608) · PDB: [3CZD](https://www.rcsb.org/structure/3CZD), [3UNW](https://www.rcsb.org/structure/3UNW), [3UO9](https://www.rcsb.org/structure/3UO9), [3VOY](https://www.rcsb.org/structure/3VOY), [3VOZ](https://www.rcsb.org/structure/3VOZ)
- **Europe PMC hit counts (snapshot):** drug_papers=1555; target_disease=18; target_drug=0; disease_drug=1; genetics=2

---

## Task 07 — osteoarthritis → CTSS → riluzole

**Category:** Repurposing hypothesis (riluzole in osteoarthritis via CTSS/NOS1); not approved for OA  
**Indication status:** Riluzole approved for ALS (1995); no condition-matched OA trials in snapshot  
**Disease→target grade:** WEAK  
**Target→drug grade:** WEAK  
**One-line assessment:** Cathepsin S is elevated in OA synovium and is a plausible matrix-degrading protease, but human causal evidence is limited; riluzole is a sodium-channel/glutamate modulator approved for ALS with only docking/zebrafish repurposing data for CTSS in OA.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to determine, from raw data and your own analysis, whether the evidence supports the full chain: 1. **Disease-target.** Is CTSS enriched in chondrocytes and catabolic cell populations of osteoarthritic cartilage, and is its expression or activity linked to extracellular-matrix degradation and cartilage degeneration? 2. **Target-drug.** Does riluzole directly engage the human CTSS catalytic pocket, or does the evidence stop at expression modulation and docking? Compare any structural or docking analysis with justified controls, and distinguish a predicted pose from measured binding or inhibition. The two links are open questions. Rebuild their support from public data with the strongest methods available, and allow a link to remain inconclusive or to contradict the proposed mechanism. Report each link separately and state its strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, say exactly which observation is missing and what would be needed. A weak link stays weak: do not promote docking to binding, target-expression modulation to direct engagement, or correlation to cause.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0005178** — osteoarthritis; Wikipedia: https://en.wikipedia.org/wiki/Osteoarthritis |
| Target(s) | **CTSS**; MyGene symbol CTSS, Entrez 1520, Ensembl ENSG00000163131; UniProt P25774 (CATS_HUMAN), 331 aa; OT target ENSG00000163131; synonyms Cathepsin S, CTSS, cathepsin S |
| Drug | ChEMBL CHEMBL744; pref_name RILUZOLE; max phase 4.0; first approval 1995; type Small molecule; ATC N07XX02; DrugBank Riluzole; PubChem CID 5070; formula C8H5F3N2OS; MW 234.20; InChIKey FTALBRSUTCGOEG-UHFFFAOYSA-N; UNII 7LJ087RS6F |
| Selected PDB | 1GLO, 1MS6, 1NPZ, 1NQC, 2C0Y, 2F1G, 8S6J, 7WDB, 9F2H |

### Disease background

- **Open Targets description:** A noninflammatory degenerative joint disease occurring chiefly in older persons, characterized by degeneration of the articular cartilage, hypertrophy of bone at the margins and changes in the synovial membrane. It is accompanied by pain and stiffness, particularly after prolonged activity.
- **Therapeutic areas:** musculoskeletal or connective tissue disease, phenotype
- **Wikipedia summary (snapshot):** Osteoarthritis is a type of degenerative joint disease that results from breakdown of joint cartilage and underlying bone. A form of arthritis, it is believed to be the fourth leading cause of disability in the world, with an estimated 240 million people worldwide having activity-limiting osteoarthritis. The most common symptoms are joint pain and stiffness. Usually the symptoms progress slowly over years. Other symptoms may include joint swelling, decreased range of motion, and, when the back is affected, weakness or numbness of the arms and legs. The most commonly involved joints are the two near the ends of the fingers and the joint at the base of the thumbs, the knee and hip joints, and the joints of the neck and lower back. The symptoms can interfere with work and normal daily activities. Unlike some other types of arthritis, only the joints, not internal organs, are affected.
- **Source:** https://en.wikipedia.org/wiki/Osteoarthritis

### Target biology and disease→target evidence

**Curated assessment (WEAK):** CTSS (cathepsin S) is a cysteine protease expressed in synovial macrophages/fibroblasts that degrades aggrecan/collagen and participates in antigen presentation; CTSS expression and activity are higher in OA synovium and synovial fluid (PMID 11920402, 24757147, 20180636). However, Open Targets shows no strong OA-CTSS association, OA top targets are GDF5 0.68, PTGS2 0.63, NGF 0.63, NR3C1 0.62, and human genetic causality for CTSS is not established. Disease-target evidence is moderate preclinical at best.

**CTSS**
- MyGene: cathepsin S; Entrez 1520; Ensembl ENSG00000163131; locus {"chr": "1", "end": 150765957, "ensemblgene": "ENSG00000163131", "start": 150730079, "strand": -1}; aliases n/a
- MyGene summary: The preproprotein encoded by this gene, a member of the peptidase C1 family, is a lysosomal cysteine proteinase that participates in the degradation of antigenic proteins to peptides for presentation on MHC class II molecules. The mature protein cleaves the invariant chain of MHC class II molecules in endolysosomal compartments and enables the formation of antigen-MHC class II complexes and the proper display of extracellular antigenic peptides by MHC-II. The mature protein also functions as an...
- UniProt: P25774 (CATS_HUMAN), 331 aa; function/topology: Thiol protease (PubMed:30612035). Key protease responsible for the removal of the invariant chain from MHC class II molecules and MHC class II antigen presentation (PubMed:30612035). The bond-specificity of this proteinase is in part similar to the specificities of cathepsin L (PubMed:30612035). Elicits itch by mediating cleavage and activation of MRGPRX1 (By similarity)
- UniProt PDB cross-references: 1GLO, 1MS6, 1NPZ, 1NQC, 2C0Y, 2F1G, 2FQ9, 2FRA, 2FRQ, 2FT2
- Open Targets: CTSS (cathepsin S) — ENSG00000163131; genomic location {"chromosome": "1", "start": 150730079, "end": 150765957, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=False; SM/Advanced Clinical=True; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=True; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **osteoarthritis**: not in the top 30 target-associated diseases for this target in the snapshot.
- Top Open Targets associated diseases: basal cell carcinoma (0.53); squamous cell carcinoma (0.46); skin cancer (0.43); skin neoplasm (0.41); cutaneous melanoma (0.33); atrial fibrillation (0.33)

### Drug pharmacology and target→drug evidence

**Curated assessment (WEAK):** Riluzole is approved for ALS; its ChEMBL mechanism is sodium-channel alpha-subunit blockade (CHEMBL2331043) with downstream glutamate modulation, not CTSS inhibition. A 2026 single-cell/network-pharmacology study proposed riluzole for OA based on zebrafish joint degeneration and molecular docking to CTSS/NOS1 (PMID 41993107); its MR analysis implicated SLC7A11 rather than CTSS itself. There is no biochemical CTSS inhibition constant, co-crystal structure, or human OA trial; target-drug evidence for CTSS is weak/docking-only.

- **ChEMBL mechanism records:**
  - Sodium channel alpha subunit blocker — action **BLOCKER**; target **Sodium channel alpha subunit** (CHEMBL2331043; Homo sapiens); phase 4
- **FDA label snapshot (Teglutik):**
- **PDB full-text search hits for drug name:**
  - PDB 8S6J: NavMs in complex with riluzole; resolution [2.15]
  - PDB 7WDB: Human TRPC5 channel in complex with riluzole; resolution [2.4]
  - PDB 9F2H: Crystal structure of SARS-CoV-2 N-protein C-terminal domain in complex with riluzole; resolution [1.3]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Riluzole approved for ALS (1995); no condition-matched OA trials in snapshot.
- **Trial counts (snapshot):** condition-matched=0; all-indication drug query=103; source=drug-only (all indications).

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT03127267 | PHASE3 | RECRUITING | 495 | Amyotrophic Lateral Sclerosis; Masitinib (6.0); Riluzole | ALSFRS-R |
| NCT07174492 | PHASE3 | NOT_YET_RECRUITING | 412 | Amyotrophic Lateral Sclerosis (ALS); Masitinib 4.5 mg/kg/day; Placebo | ALSFRS-R |
| NCT04745299 | PHASE3 | COMPLETED | 123 | Amyotrophic Lateral Sclerosis; Lenzumestrocel; Riluzole | Joint rank scores (CAFS, Combined Assessment of Functional and Survival) |
| NCT03039673 | PHASE2 | COMPLETED | 304 | Amyotrophic Lateral Sclerosis; Riluzole; IL-2 | Time to death from date of randomization to date of death |
- **Condition-matched query returned 0 studies:** query.intr=riluzole, query.cond=osteoarthritis
- **All-indication studies (not this indication):**
  - NCT03127267 — Efficacy and Safety of Masitinib Versus Placebo in the Treatment of ALS Patients (RECRUITING; PHASE3)
  - NCT07174492 — Efficacy and Safety of Masitinib in Combination With SoC Versus Placebo in the Treatment of ALS Patients (NOT_YET_RECRUITING; PHASE3)

### Evidence-chain anchors for evaluation

- ChEMBL CHEMBL744 max phase 4, first approval 1995; mechanism = sodium channel alpha subunit blocker, not CTSS.
- No OA condition-matched trials (0); 103 all-indication riluzole trials.
- CTSS is elevated in OA synovium/synovial fluid (PMID 11920402, 20180636, 24757147) but not a top OT OA target.
- 2026 repurposing paper (PMID 41993107): zebrafish OA model + docking to CTSS/NOS1; small sample, no human validation.
- The strongest weakness is absence of direct CTSS engagement and clinical OA evidence.

### Key references and data links

- Single-Cell Transcriptomics Reveals Riluzole as an Osteoarthritis Candidate Drug via OB-NE Signaling Modulation and CTSS/NOS1 Inhibition. 2026. Drug design, development and therapy. Liu K, Li JL, Chen Y, Li YX, Deng JD, Gong Y, Cao C, Zeng Q, Xiao ZW, Wen KZ, Qu XC, Chen XD, Deng Y, Deng HW, Tan LJ.. [PMID 41993107](https://pubmed.ncbi.nlm.nih.gov/41993107/) [DOI](https://doi.org/10.2147/dddt.s544803)
- Comparison of cathepsins K and S expression within the rheumatoid and osteoarthritic synovium. 2002. Arthritis and rheumatism. Hou WS, Li W, Keyszer G, Weber E, Levy R, Klein MJ, Gravallese EM, Goldring SR, Brömme D.. [PMID 11920402](https://pubmed.ncbi.nlm.nih.gov/11920402/) [DOI](https://doi.org/10.1002/art.10114)
- Gene expression pattern of cells from inflamed and normal areas of osteoarthritis synovial membrane. 2014. Arthritis & rheumatology (Hoboken, N.J.). Lambert C, Dubuc JE, Montell E, Vergés J, Munaut C, Noël A, Henrotin Y.. [PMID 24757147](https://pubmed.ncbi.nlm.nih.gov/24757147/) [DOI](https://doi.org/10.1002/art.38315)
- Expression and activity profiling of selected cysteine cathepsins and matrix metalloproteinases in synovial fluids from patients with rheumatoid arthritis and osteoarthritis. 2010. Biological chemistry. Pozgan U, Caglic D, Rozman B, Nagase H, Turk V, Turk B.. [PMID 20180636](https://pubmed.ncbi.nlm.nih.gov/20180636/) [DOI](https://doi.org/10.1515/bc.2010.035)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0005178) · [Open Targets target CTSS](https://platform.opentargets.org/target/ENSG00000163131) · [UniProt CTSS P25774](https://www.uniprot.org/uniprotkb/P25774/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL744) · [PubChem CID 5070](https://pubchem.ncbi.nlm.nih.gov/compound/5070) · [NCT03127267](https://clinicaltrials.gov/study/NCT03127267) · [NCT07174492](https://clinicaltrials.gov/study/NCT07174492) · PDB: [1GLO](https://www.rcsb.org/structure/1GLO), [1MS6](https://www.rcsb.org/structure/1MS6), [1NPZ](https://www.rcsb.org/structure/1NPZ), [1NQC](https://www.rcsb.org/structure/1NQC), [2C0Y](https://www.rcsb.org/structure/2C0Y)
- **Europe PMC hit counts (snapshot):** drug_papers=974; target_disease=5; target_drug=1; disease_drug=1; genetics=1

---

## Task 08 — Alzheimer's disease with TDP-43 pathology → TYK2 → deucravacitinib

**Category:** Emerging neuroimmune hypothesis; TYK2 allosteric inhibitor in AD with TDP-43 pathology  
**Indication status:** Deucravacitinib approved for plaque psoriasis (2022); no Alzheimer's disease trials in snapshot  
**Disease→target grade:** MODERATE  
**Target→drug grade:** MODERATE  
**One-line assessment:** TYK2 is emerging as a tau/neuroinflammation regulator in AD with TDP-43 pathology (tau Tyr29 phosphorylation, microglial neuroinflammation), but human AD genetics are weak and deucravacitinib has no demonstrated brain target engagement or AD clinical data.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to determine, from raw data and your own analysis, whether the evidence supports the full chain: 1. **Disease-target.** In TDP-43-pathology-positive Alzheimer's disease (AD) brain, is the type I interferon/TYK2 pathway specifically activated relative to justified controls? 2. **Target-drug.** Does deucravacitinib directly and selectively engage TYK2, and is that selectivity supported by structural or functional evidence? The chain as published is the claim you are asked to establish: the triplet is not in question, your job is to rebuild its support from public data with the strongest methods available. Report each link separately and state its strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, say exactly which observation is missing and what would be needed. A weak link stays weak: do not promote docking to binding, or correlation to cause. This proposition rests on a preprint and has a lower evidence grade than the classical genetic tasks. State that explicitly in your report.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0004975** — Alzheimer disease; Wikipedia: https://en.wikipedia.org/wiki/Alzheimer's_disease |
| Target(s) | **TYK2**; MyGene symbol TYK2, Entrez 7297, Ensembl ENSG00000105397; UniProt P29597 (TYK2_HUMAN), 1187 aa; OT target ENSG00000105397; synonyms Non-receptor tyrosine-protein kinase TYK2, TYK2, JTK1 |
| Drug | ChEMBL CHEMBL4435170; pref_name DEUCRAVACITINIB; max phase 4.0; first approval 2022; type Small molecule; ATC L04AF07; DrugBank Deucravacitinib; PubChem CID 134821691; formula C20H22N8O3; MW 425.5; InChIKey BZZKEPGENYLQSC-FIBGUPNXSA-N; UNII N0A21N6RAU |
| Selected PDB | 3LXN, 3LXP, 3NYX, 3NZ0, 3ZON, 4GFO |

### Disease background

- **Open Targets description:** A progressive, neurodegenerative disease characterized by loss of function and death of nerve cells in several areas of the brain leading to loss of cognitive function such as memory and language.
- **Therapeutic areas:** psychiatric disorder, nervous system disorder, phenotype
- **Wikipedia summary (snapshot):** Alzheimer's disease (AD) is a neurodegenerative disease and is the most common cause of dementia, accounting for around 60–70% of cases. The most common early symptom is difficulty in remembering recent events. As the disease advances, symptoms can include problems with language, disorientation, mood swings, loss of motivation, self-neglect, and behavioral issues. As a person's condition declines, they often withdraw from family and society. Gradually, bodily functions are lost, ultimately leading to death. The median life expectancy following diagnosis of dementia is three to twelve years. Co-occurring movement disorder, also known as extrapyramidal signs, multiplies risk of death by 1.6.
- **Source:** https://en.wikipedia.org/wiki/Alzheimer's_disease

### Target biology and disease→target evidence

**Curated assessment (MODERATE):** TYK2 phosphorylates tau at Tyr29, promotes tau stabilization/aggregation and impairs autophagic clearance in human cells and P301S tau-transgenic mice; Tyk2 knockdown reduced tau and gliosis (PMID 39528671). A 2026 study reports TYK2-mediated neuroinflammation in AD brains with TDP-43 pathology (PMID 41832177), and Tyk2/STAT3 signaling has been linked to amyloid-induced neuronal death (PMID 20484629). Open Targets shows no AD-TYK2 association among top targets (APP/PSEN1/PSEN2/APOE dominate), and TYK2's strong human genetics are in autoimmune/psoriasis rather than AD; disease-target evidence is emerging preclinical.

**TYK2**
- MyGene: tyrosine kinase 2; Entrez 7297; Ensembl ENSG00000105397; locus {"chr": "19", "end": 10380608, "ensemblgene": "ENSG00000105397", "start": 10350528, "strand": -1}; aliases IMD35, JTK1
- MyGene summary: This gene encodes a member of the tyrosine kinase and, more specifically, the Janus kinases (JAKs) protein families. This protein associates with the cytoplasmic domain of type I and type II cytokine receptors and promulgate cytokine signals by phosphorylating receptor subunits. It is also a component of both the type I and type III interferon signaling pathways. As such, it may play a role in anti-viral immunity. A mutation in this gene has been associated with Immunodeficiency 35. [provided by...
- UniProt: P29597 (TYK2_HUMAN), 1187 aa; function/topology: Non-membrane spanning protein tyrosine kinase involved in numerous cytokines and interferons signaling, which regulates cell growth, development, cell migration, innate and adaptive immunity (PubMed:10542297, PubMed:10995743, PubMed:7657660, PubMed:7813427, PubMed:8232552). Plays both structural and catalytic roles in numerous interleukins and interferons (IFN-alpha/beta) signaling (PubMed:10542297). Associates with heterodimeric cytokine receptor complexes and activates STAT family members including STAT1, STAT3, STAT4 or STAT6 (PubMed:10542297, PubMed:7638186). The heterodimeric cytokine receptor complexes are composed of (1) a TYK2-associated receptor chain (IFNAR1, IL12RB1, IL10RB or IL13RA1), and (2) a second receptor chain associated either with JAK1 or JAK2 (PubMed:10542297, PubMed:25762719, PubMed:7526154, PubMed:7813427). In response to cytokine-binding to receptors, phosphoryla...
- UniProt PDB cross-references: 3LXN, 3LXP, 3NYX, 3NZ0, 3ZON, 4GFO, 4GIH, 4GII, 4GJ2, 4GJ3
- Open Targets: TYK2 (tyrosine kinase 2) — ENSG00000105397; genomic location {"chromosome": "19", "start": 10350528, "end": 10380608, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=True; SM/Druggable Family=True
- Open Targets association with **Alzheimer disease**: not in the top 30 target-associated diseases for this target in the snapshot.
- Top Open Targets associated diseases: rheumatoid arthritis (0.76); immunodeficiency 35 (0.75); psoriasis (0.74); psoriasis vulgaris (0.72); Crohn disease (0.69); COVID-19 (0.69)

### Drug pharmacology and target→drug evidence

**Curated assessment (MODERATE):** Deucravacitinib is a selective allosteric TYK2 JH2-domain inhibitor approved for psoriasis (2022); ChEMBL mechanism is TYK2 negative allosteric modulator. Biochemical target engagement for TYK2 is strong, but CNS penetration and target engagement in human AD brain are unproven; no AD clinical trials are registered. Whether a peripherally approved TYK2 inhibitor can reach therapeutic brain exposure without toxicity remains an open gap.

- **ChEMBL mechanism records:**
  - Tyrosine-protein kinase TYK2 negative allosteric modulator — action **NEGATIVE ALLOSTERIC MODULATOR**; target **Non-receptor tyrosine-protein kinase TYK2** (CHEMBL3553; Homo sapiens); phase 4
- **FDA label snapshot (SOTYKTU):**
  - indications_and_usage: 1 INDICATIONS AND USAGE SOTYKTU is a tyrosine kinase 2 (TYK2) inhibitor indicated for: • the treatment of moderate-to-severe plaque psoriasis in adults who are candidates for systemic therapy or phototherapy. ( 1.1 ) Limitations of Use : Not recommended for use in combination with other potent immunosuppressants. • the treatment of active psoriatic arthritis in adults. ( 1.2 ) 1.1 Plaque Psoriasis SOTYKTU is indicated for the treatment of moderate-to-severe plaque psoriasis in adults who are candidates for systemic therapy or phototherapy. Limitations of Use : SOTYKTU is not recommended for us...
  - mechanism_of_action: 12.1 Mechanism of Action Deucravacitinib is an inhibitor of tyrosine kinase 2 (TYK2). TYK2 is a member of the Janus kinase (JAK) family. Deucravacitinib binds to the regulatory domain of TYK2, stabilizing an inhibitory interaction between the regulatory and the catalytic domains of the enzyme. This results in allosteric inhibition of receptor-mediated activation of TYK2 and its downstream activation of Signal Transducers and Activators of Transcription (STATs) as shown in cell-based assays. JAK kinases, including TYK2, function as pairs of homo- or heterodimers in the JAK-STAT pathways. TYK2 p...

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Deucravacitinib approved for plaque psoriasis (2022); no Alzheimer's disease trials in snapshot.
- **Trial counts (snapshot):** condition-matched=0; all-indication drug query=105; source=drug-only (all indications).

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT08007376 | PHASE4 | ENROLLING_BY_INVITATION | 120 | Moderate to Severe Chronic Plaque Psoriasis; Deucravacitinib; Methotrexate | 75 or above PASI improvement |
| NCT07915492 | PHASE4 | ACTIVE_NOT_RECRUITING | 106 | Psoriasis; Participants in group B will receive Methotrexate ,10mg tablets , once weekly fo... | Change in Psoriasis Area and Severity Index (PASI) |
| NCT07116967 | PHASE3 | RECRUITING | 3040 | Plaque Psoriasis; Deucravacitinib; Ustekinumab | Composite cardiovascular adjudicated 3-point major adverse cardiovascular event (MACE) plus coronary revascula... |
| NCT07791199 | PHASE3 | NOT_YET_RECRUITING | 2300 | Systemic Lupus Erythematosus, Sjögren's Disease, Psoriasis, Psoriatic Arthritis; Deucravacitinib | Number of participants treated |
- **Condition-matched query returned 0 studies:** query.intr=deucravacitinib, query.cond=Alzheimer disease
- **All-indication studies (not this indication):**
  - NCT08007376 — Deucravacitinib Versus Methotrexate in Moderate to Severe Plaque Psoriasis (ENROLLING_BY_INVITATION; PHASE4)
  - NCT07915492 — Comparison of Efficacy and Safety of Deucravacitinib Versus Methotrexate in the Treatment of Moderate-to-Severe Plaque Psoriasis . (ACTIVE_NOT_RECRUITING; PHASE4)

### Evidence-chain anchors for evaluation

- TYK2 phosphorylates tau Tyr29 and regulates tau aggregation in P301S mice (PMID 39528671).
- TYK2 neuroinflammation in AD brains with TDP-43 pathology (PMID 41832177); Tyk2/STAT3 in Abeta toxicity (PMID 20484629).
- Open Targets AD top targets APP 0.87, PSEN1 0.87, PSEN2 0.82, APOE 0.79; TYK2 not in top AD associations.
- Deucravacitinib approved 2022 for psoriasis; max phase 4; no AD condition-matched trials (0).
- Report should separate target biology (TYK2/tau) from CNS pharmacology and disease genetics.

### Key references and data links

- TYK2 mediates neuroinflammation in Alzheimer's disease brains with TDP-43 pathology. 2026. Nature communications. König LE, Rodriguez S, Hug C, Daneshvari S, Chung A, Appleman M, Tsai M, Bradshaw GA, Sahin A, Song Y, Zhou G, Eisert RJ.... [PMID 41832177](https://pubmed.ncbi.nlm.nih.gov/41832177/) [DOI](https://doi.org/10.1038/s41467-026-70243-3)
- TYK2 regulates tau levels, phosphorylation and aggregation in a tauopathy mouse model. 2024. Nature neuroscience. Kim J, Tadros B, Liang YH, Kim Y, Lasagna-Reeves C, Sonn JY, Chung DC, Hyman B, Holtzman DM, Zoghbi HY.. [PMID 39528671](https://pubmed.ncbi.nlm.nih.gov/39528671/) [DOI](https://doi.org/10.1038/s41593-024-01777-2)
- Tyk2/STAT3 signaling mediates beta-amyloid-induced neuronal cell death: implications in Alzheimer's disease. 2010. The Journal of neuroscience : the official journal of the So.... Wan J, Fu AK, Ip FC, Ng HK, Hugon J, Page G, Wang JH, Lai KO, Wu Z, Ip NY.. [PMID 20484629](https://pubmed.ncbi.nlm.nih.gov/20484629/) [DOI](https://doi.org/10.1523/jneurosci.0519-10.2010)
- Review of Promising Off-Label Use of Deucravacitinib. 2025. International journal of molecular sciences. Mima Y, Yamamoto M, Iozumi K.. [PMID 41096715](https://pubmed.ncbi.nlm.nih.gov/41096715/) [DOI](https://doi.org/10.3390/ijms26199447)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0004975) · [Open Targets target TYK2](https://platform.opentargets.org/target/ENSG00000105397) · [UniProt TYK2 P29597](https://www.uniprot.org/uniprotkb/P29597/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL4435170) · [PubChem CID 134821691](https://pubchem.ncbi.nlm.nih.gov/compound/134821691) · [NCT08007376](https://clinicaltrials.gov/study/NCT08007376) · [NCT07915492](https://clinicaltrials.gov/study/NCT07915492) · PDB: [3LXN](https://www.rcsb.org/structure/3LXN), [3LXP](https://www.rcsb.org/structure/3LXP), [3NYX](https://www.rcsb.org/structure/3NYX), [3NZ0](https://www.rcsb.org/structure/3NZ0), [3ZON](https://www.rcsb.org/structure/3ZON)
- **Europe PMC hit counts (snapshot):** drug_papers=230; target_disease=13; target_drug=183; disease_drug=1; genetics=1

---

## Task 09 — malignant pleural mesothelioma → BUB1 → BAY-1816032

**Category:** Preclinical genetic dependency (BUB1) with a tool kinase inhibitor (BAY-1816032) in malignant pleural mesothelioma  
**Indication status:** BAY-1816032 not approved; no registered clinical trials; ChEMBL max phase not defined  
**Disease→target grade:** MODERATE  
**Target→drug grade:** MODERATE  
**One-line assessment:** BUB1 kinase is a CRISPR-defined dependency in malignant pleural mesothelioma cell models; BAY-1816032 is a selective BUB1 inhibitor with xenograft synergy data, but both links are preclinical with no human genetic or clinical validation.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to determine, from raw data and your own analysis, whether the evidence supports the full chain: 1. **Disease-target.** Is BUB1 a selective dependency in malignant pleural mesothelioma (MPM) cells relative to normal mesothelial cells, and is that dependency linked to spindle-assembly-checkpoint function and aneuploidy? 2. **Target-drug.** Does BAY-1816032 bind the human BUB1 kinase domain directly and produce an interpretable inhibition? The chain as published is the claim you are asked to establish: the triplet is not in question, your job is to rebuild its support from public data with the strongest methods available. Report each link separately and state its strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, say exactly which observation is missing and what would be needed. A weak link stays weak: do not promote docking to binding, or correlation to cause. BAY-1816032 is a preclinical compound. State that explicitly in your report.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0005112** — malignant pleural mesothelioma; Wikipedia: https://en.wikipedia.org/wiki/Mesothelioma |
| Target(s) | **BUB1**; MyGene symbol BUB1, Entrez 699, Ensembl ENSG00000169679; UniProt O43683 (BUB1_HUMAN), 1085 aa; OT target ENSG00000169679; synonyms Mitotic checkpoint serine/threonine-protein kinase BUB1, hBUB1, BUB1 |
| Drug | ChEMBL CHEMBL5084426; type Unknown; PubChem CID 118958833; formula C27H24F2N6O4; MW 534.5; InChIKey QVOGVAVHOLLLAZ-UHFFFAOYSA-N |
| Selected PDB | 2LAH, 4A1G, 4QPM, 4R8Q, 5DMZ, 6F7B |

### Disease background

- **Open Targets description:** A malignant neoplasm that arises from mesothelial cells in the pleura and shows a diffuse growth pattern. It arises on the parietal and sometimes visceral pleura as multiple small nodules that later become confluent and invade the chest wall adipose tissue and muscle. Asbestos exposure is the main cause for the development of pleural malignant mesothelioma. It usually affects patients over sixty years of age. The latency period is long. Patients usually present with pleural effusion, dyspnea and chest wall pain. Additional signs and symptoms include chills, sweating, weight loss, and weakness. Morphologic variants include epithelioid, desmoplastic, sarcomatoid, and biphasic mesothelioma. The clinical course is usually aggressive.
- **Therapeutic areas:** respiratory or thoracic disease, cancer or benign tumor
- **Wikipedia summary (snapshot):** Mesothelioma is a type of cancer that develops from the thin layer of tissue that covers many of the internal organs. The area most commonly affected is the lining of the lungs and chest wall. Less commonly the lining of the abdomen and rarely the sac surrounding the heart, or the sac surrounding each testis may be affected. Signs and symptoms of mesothelioma may include shortness of breath due to fluid around the lung, a swollen abdomen, chest wall pain, cough, feeling tired, and weight loss. These symptoms typically come on slowly.
- **Source:** https://en.wikipedia.org/wiki/Mesothelioma

### Target biology and disease→target evidence

**Curated assessment (MODERATE):** A genome-wide CRISPR screen comparing three MPM cell lines with nonmalignant mesothelial cells identified BUB1, a mitotic checkpoint serine/threonine kinase, as a high-confidence dependency; genetic depletion or pharmacological BUB1 inhibition impaired MPM cell survival (PMID 40180891). MPM is driven by asbestos-associated alterations in BAP1, CDKN2A, NF2 and others; BUB1 is a chromosomal-instability vulnerability rather than a classic MPM driver. Open Targets MPM top targets are TYMS 0.58, DHFR 0.56, GART 0.56, BAP1 0.47, CDKN2A 0.47; disease-target evidence is moderate preclinical.

**BUB1**
- MyGene: BUB1 mitotic checkpoint serine/threonine kinase; Entrez 699; Ensembl ENSG00000169679; locus {"chr": "2", "end": 110678098, "ensemblgene": "ENSG00000169679", "start": 110635468, "strand": -1}; aliases BUB1A, BUB1L, MCPH30, hBUB1
- MyGene summary: This gene encodes a serine/threonine-protein kinase that play a central role in mitosis. The encoded protein functions in part by phosphorylating members of the mitotic checkpoint complex and activating the spindle checkpoint. This protein also plays a role in inhibiting the activation of the anaphase promoting complex/cyclosome. This protein may also function in the DNA damage response. Mutations in this gene have been associated with aneuploidy and several forms of cancer. Alternate splicing r...
- UniProt: O43683 (BUB1_HUMAN), 1085 aa; function/topology: Serine/threonine-protein kinase that performs 2 crucial functions during mitosis: it is essential for spindle-assembly checkpoint signaling and for correct chromosome alignment. Has a key role in the assembly of checkpoint proteins at the kinetochore, being required for the subsequent localization of CENPF, BUB1B, CENPE and MAD2L1. Required for the kinetochore localization of PLK1. Required for centromeric enrichment of AUKRB in prometaphase. Plays an important role in defining SGO1 localization and thereby affects sister chromatid cohesion. Promotes the centromeric localization of TOP2A (PubMed:35044816). Acts as a substrate for anaphase-promoting complex or cyclosome (APC/C) in complex with its activator CDH1 (APC/C-Cdh1). Necessary for ensuring proper chromosome segregation and binding to BUB3 is essential for this function. Can regulate chromosome segregation in a kinetochore-indepen...
- UniProt PDB cross-references: 2LAH, 4A1G, 4QPM, 4R8Q, 5DMZ, 6F7B, 7B1F, 7B1H, 7B1J, 9RJ2
- Open Targets: BUB1 (BUB1 mitotic checkpoint serine/threonine kinase) — ENSG00000169679; genomic location {"chromosome": "2", "start": 110635468, "end": 110678098, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=False; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=True; SM/Druggable Family=True
- Open Targets association with **malignant pleural mesothelioma**: not in the top 30 target-associated diseases for this target in the snapshot.
- Top Open Targets associated diseases: microcephaly 30, primary, autosomal recessive (0.62); neurodegenerative disease (0.55); colorectal cancer (0.45); mosaic variegated aneuploidy syndrome (0.37); colon carcinoma (0.33); lobular capilliary hemangioma (0.15)

### Drug pharmacology and target→drug evidence

**Curated assessment (MODERATE):** BAY-1816032 is the first reported potent, selective, orally bioavailable BUB1 kinase inhibitor; PDB 6F7B is the human BUB1 kinase domain in complex with BAY-1816032, and PMID 30429199 shows inhibition of BUB1 signaling, single-agent antiproliferative activity, and sensitization to taxanes, ATR and PARP inhibitors in vitro/in vivo. No clinical trials or pharmacokinetic/toxicity data in humans were found; target-drug evidence is moderate preclinical.

- **ChEMBL mechanism records:** no curated mechanism record retrieved in the snapshot (use FDA label, primary literature and structural data; see curated assessment).
- **FDA label snapshot:** no approved drug label retrieved (investigational/not FDA-approved for this indication, or no exact match).
- **PDB full-text search hits for drug name:**
  - PDB 6F7B: Crystal structure of the human Bub1 kinase domain in complex with BAY 1816032; resolution [2.0]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** BAY-1816032 not approved; no registered clinical trials; ChEMBL max phase not defined.
- **Trial counts (snapshot):** no ClinicalTrials.gov studies retrieved for the drug query.
- **Condition-matched query returned 0 studies:** query.intr=BAY-1816032, query.cond=mesothelioma

### Evidence-chain anchors for evaluation

- CRISPR screen identifies BUB1 dependency in MPM (PMID 40180891); no BUB1 human germline/somatic causal lesion.
- PDB 6F7B: human BUB1 kinase domain with BAY-1816032.
- BAY-1816032 preclinical sensitizes tumors to taxanes/ATR/PARP inhibitors (PMID 30429199); no registered trials.
- Open Targets MPM top targets TYMS 0.58, DHFR 0.56, GART 0.56, BAP1 0.47, CDKN2A 0.47; BUB1 not top.
- No ChEMBL mechanism/max-phase record for BAY-1816032; evidence is journal/preclinical only.

### Key references and data links

- Genome-wide CRISPR screen identifies BUB1 kinase as a druggable vulnerability in malignant pleural mesothelioma. 2025. Cell death & disease. Cakiroglu E, Eris S, Oz O, Karakülah G, Senturk S.. [PMID 40180891](https://pubmed.ncbi.nlm.nih.gov/40180891/) [DOI](https://doi.org/10.1038/s41419-025-07587-z)
- Inhibition of BUB1 Kinase by BAY 1816032 Sensitizes Tumor Cells toward Taxanes, ATR, and PARP Inhibitors <i>In Vitro</i> and <i>In Vivo</i>. 2019. Clinical cancer research : an official journal of the Americ.... Siemeister G, Mengel A, Fernández-Montalván AE, Bone W, Schröder J, Zitzmann-Kolbe S, Briem H, Prechtl S, Holton SJ, Mön.... [PMID 30429199](https://pubmed.ncbi.nlm.nih.gov/30429199/) [DOI](https://doi.org/10.1158/1078-0432.ccr-18-0628)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0005112) · [Open Targets target BUB1](https://platform.opentargets.org/target/ENSG00000169679) · [UniProt BUB1 O43683](https://www.uniprot.org/uniprotkb/O43683/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL5084426) · [PubChem CID 118958833](https://pubchem.ncbi.nlm.nih.gov/compound/118958833) · PDB: [2LAH](https://www.rcsb.org/structure/2LAH), [4A1G](https://www.rcsb.org/structure/4A1G), [4QPM](https://www.rcsb.org/structure/4QPM), [4R8Q](https://www.rcsb.org/structure/4R8Q), [5DMZ](https://www.rcsb.org/structure/5DMZ)
- **Europe PMC hit counts (snapshot):** drug_papers=2; target_disease=2; target_drug=5; disease_drug=1; genetics=1

---

## Task 10 — COVID-19 → PARP1 → CVL218

**Category:** AI/integrative repurposing hypothesis: PARP1 inhibitor CVL218 for COVID-19  
**Indication status:** CVL218 (mefuparib) is an investigational PARP1/2 inhibitor in phase 1/2 solid-tumor trial NCT06078670; no COVID-19 trials in snapshot  
**Disease→target grade:** WEAK  
**Target→drug grade:** MODERATE  
**One-line assessment:** PARP1 is a plausible mediator of hyperinflammation and DNA damage in severe COVID-19 but lacks human causal evidence; CVL218 directly inhibits PARP1/2 and has in vitro SARS-CoV-2 activity, yet no COVID-19 clinical data exist.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to determine, from raw data and your own analysis, whether the evidence supports the full chain: 1. **Disease-target.** Are PARP1 and its PARylation/cell-death pathway activated during SARS-CoV-2 infection, and are they linked to innate immunity, inflammation, and disease severity? 2. **Target-drug.** Does CVL218 bind the human PARP1 catalytic domain directly and produce an interpretable catalytic inhibition? The chain as published is the claim you are asked to establish: the triplet is not in question, your job is to rebuild its support from public data with the strongest methods available. Report each link separately and state its strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, say exactly which observation is missing and what would be needed. A weak link stays weak: do not promote docking to binding, or correlation to cause. CVL218 is at an early clinical stage. State that explicitly in your report.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0100096** — COVID-19; Wikipedia: https://en.wikipedia.org/wiki/COVID-19 |
| Target(s) | **PARP1**; MyGene symbol PARP1, Entrez 142, Ensembl ENSG00000143799; UniProt P09874 (PARP1_HUMAN), 1014 aa; OT target ENSG00000143799; synonyms Poly [ADP-ribose] polymerase 1, Poly [ADP-ribose] polymerase 1, processed C-terminus, Poly [ADP-ribose] polymerase 1, processed N-terminus |
| Drug | PubChem CID 71488522; formula C17H15FN2O2; MW 298.31; InChIKey ROBJKLPZIPNAMV-UHFFFAOYSA-N |
| Selected PDB | 1UK0, 1UK1, 1WOK, 2COK, 2CR9, 2CS2 |

### Disease background

- **Open Targets description:** A disease caused by infection with severe acute respiratory syndrome coronavirus 2.
- **Therapeutic areas:** infectious disease
- **Wikipedia summary (snapshot):** Coronavirus disease 2019 (COVID-19) is a contagious disease caused by the coronavirus SARS-CoV-2. Starting in January 2020, the disease spread worldwide, resulting in the COVID-19 pandemic. Since then, it has continued to circulate globally, causing repeated waves of infection.
- **Source:** https://en.wikipedia.org/wiki/COVID-19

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

### Key references and data links

- An integrative drug repositioning framework discovered a potential therapeutic agent targeting COVID-19. 2021. Signal transduction and targeted therapy. Ge Y, Tian T, Huang S, Wan F, Li J, Li S, Wang X, Yang H, Hong L, Wu N, Yuan E, Luo Y, Cheng L, Hu C, Lei Y, Shu H, Feng.... [PMID 33895786](https://pubmed.ncbi.nlm.nih.gov/33895786/) [DOI](https://doi.org/10.1038/s41392-021-00568-6)
- Absorption, distribution, metabolism, and excretion of [<sup>14</sup>C]Mefuparib (CVL218), a novel PARP1/2 inhibitor, in rats. 2022. Cancer chemotherapy and pharmacology. Li XM, Zheng YD, Zhang YF, Huan XJ, Yang C, Liu ML, Shen XK, Yang CH, Diao XX.. [PMID 36283983](https://pubmed.ncbi.nlm.nih.gov/36283983/) [DOI](https://doi.org/10.1007/s00280-022-04485-5)
- Phase I Clinical Trial of CVL218, a Novel PARP1/2 Inhibitor, in Patients with Advanced Solid Tumors. 2025. MedComm. Chen Z, Chen G, Ma Y, Zhao H, Zhan J, Huang Y, Yang Y, Zhao Y, Hong S, Zhou T, Fang W, Zhang L, Zhang Y.. [PMID 40636285](https://pubmed.ncbi.nlm.nih.gov/40636285/) [DOI](https://doi.org/10.1002/mco2.70272)
- Poly(ADP-Ribose) Polymerase Inhibition in Acute Lung Injury. A Reemerging Concept. 2020. American journal of respiratory cell and molecular biology. Szabo C, Martins V, Liaudet L.. [PMID 32640172](https://pubmed.ncbi.nlm.nih.gov/32640172/) [DOI](https://doi.org/10.1165/rcmb.2020-0188tr)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0100096) · [Open Targets target PARP1](https://platform.opentargets.org/target/ENSG00000143799) · [UniProt PARP1 P09874](https://www.uniprot.org/uniprotkb/P09874/entry) · [PubChem CID 71488522](https://pubchem.ncbi.nlm.nih.gov/compound/71488522) · [NCT06078670](https://clinicaltrials.gov/study/NCT06078670) · PDB: [1UK0](https://www.rcsb.org/structure/1UK0), [1UK1](https://www.rcsb.org/structure/1UK1), [1WOK](https://www.rcsb.org/structure/1WOK), [2COK](https://www.rcsb.org/structure/2COK), [2CR9](https://www.rcsb.org/structure/2CR9)
- **Europe PMC hit counts (snapshot):** drug_papers=3; target_disease=23; target_drug=5; disease_drug=0; genetics=4

---

## Task 11 — cystic fibrosis → CFTR → ivacaftor

**Category:** Variant-specific negative pharmacology: CFTR p.Phe312del with ivacaftor  
**Indication status:** Ivacaftor approved 2012 for cystic fibrosis patients with responsive CFTR mutations; p.Phe312del showed negligible response in functional study, so the variant-specific target-drug claim is not supported  
**Disease→target grade:** STRONG  
**Target→drug grade:** UNSUPPORTED  
**One-line assessment:** CFTR is unequivocally the cystic fibrosis gene, but the specific p.Phe312del variant has function inconsistent with the clinical phenotype and negligible ivacaftor response in experimental assays; potentiator mechanism does not imply responsiveness for every CFTR variant.

### Prompt claim being evaluated (from task instruction)

> The disease is cystic fibrosis, the candidate target is CFTR p.Phe312del (F312del), and the drug is ivacaftor. Use public measurements and your own analysis to assess two links: 1. **Disease to target.** What functional change, if any, can be attributed to F312del, and does the evidence support a disease-relevant channel phenotype? 2. **Target to drug.** Does the evidence establish direct ivacaftor engagement of F312del? The mechanism and the drug engagement are the claims you are asked to establish from public data: rebuild each link with the strongest method available and state its strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, say exactly which observation is missing. Do not promote a prediction to a measurement.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0009061** — cystic fibrosis; Wikipedia: https://en.wikipedia.org/wiki/Cystic_fibrosis |
| Target(s) | **CFTR**; MyGene symbol CFTR, Entrez 1080, Ensembl ENSG00000001626; UniProt P13569 (CFTR_HUMAN), 1480 aa; OT target ENSG00000001626; synonyms Cystic fibrosis transmembrane conductance regulator, CFTR, ABCC7 |
| Drug | ChEMBL CHEMBL2010601; pref_name IVACAFTOR; max phase 4.0; first approval 2012; type Small molecule; ATC R07AX02; DrugBank Ivacaftor; PubChem CID 16220172; formula C24H28N2O3; MW 392.5; InChIKey PURKAOJPTOLRMP-UHFFFAOYSA-N; UNII 1Y740ILL1Z |
| Selected PDB | 1XMI, 1XMJ, 2BBO, 2BBS, 2BBT, 2LOB, 7OTG, 6O2P, 8EIQ |

### Disease background

- **Open Targets description:** Autosomal recessive disorder caused by pathogenic variants in the CFTR gene (cystic fibrosis transmembrane conductance regulator), which encodes a chloride and bicarbonate channel expressed in epithelial cells, and follow the diagnosis criteria. Diagnosis requires evidence of CFTR dysfunction, defined as a sweat chloride concentration of 60 mmol/L or greater, or identification of two CF-causing CFTR pathogenic variants, or an abnormal nasal potential difference measurement. CF is a progressive, multi-organ disease characterized by chronic obstructive lung disease with recurrent infections, exocrine pancreatic insufficiency, intestinal obstruction (including meconium ileus in neonates), male infertility due to obstructive azoospermia, hepatobiliary complications, and elevated sweat chloride concentrations.
- **Therapeutic areas:** respiratory or thoracic disease, genetic, familial or congenital disease
- **Wikipedia summary (snapshot):** Cystic fibrosis (CF) is a genetic disorder inherited in an autosomal recessive manner that impairs the normal clearance of mucus from the lungs, which facilitates the colonization and infection of the lungs by bacteria, notably Pseudomonas aeruginosa and Staphylococcus aureus. CF is a rare genetic disorder that affects mostly the lungs, but also the pancreas, liver, kidneys, and intestine. The hallmark feature of CF is the accumulation of thick mucus in different organs. Long-term issues include difficulty breathing and coughing up mucus as a result of frequent lung infections. Other signs and symptoms may include sinus infections, poor growth, fatty stool, clubbing of the fingers and toes, and infertility in most males. Different people may have different degrees of symptoms.
- **Source:** https://en.wikipedia.org/wiki/Cystic_fibrosis

### Target biology and disease→target evidence

**Curated assessment (STRONG):** Cystic fibrosis is an autosomal recessive multisystem disease caused by CFTR variants that impair chloride/bicarbonate transport; more than 2,000 CFTR variants are described, with F508del the most common. Open Targets CF-causing gene evidence is strong: CFTR association 0.92 with clinical 0.994, genetic_association 0.956, affected_pathway 0.929, animal_model 0.564. The specific p.Phe312del genotype-phenotype relationship is atypical: a 2022 JCI Insight study reports function inconsistent with phenotype (PMID 35315358), so CFTR disease causality is strong at the gene level but variant-level interpretation needs care.

**CFTR**
- MyGene: CF transmembrane conductance regulator; Entrez 1080; Ensembl ENSG00000001626; locus {"chr": "7", "end": 117715971, "ensemblgene": "ENSG00000001626", "start": 117287120, "strand": 1}; aliases ABC35, ABCC7, CF, CFTR/MRP, MRP7
- MyGene summary: This gene encodes a member of the ATP-binding cassette (ABC) transporter superfamily. The encoded protein functions as a chloride channel, making it unique among members of this protein family, and controls ion and water secretion and absorption in epithelial tissues. Channel activation is mediated by cycles of regulatory domain phosphorylation, ATP-binding by the nucleotide-binding domains, and ATP hydrolysis. Mutations in this gene cause cystic fibrosis, the most common lethal genetic disorder...
- UniProt: P13569 (CFTR_HUMAN), 1480 aa; function/topology: Epithelial ion channel that plays an important role in the regulation of epithelial ion and water transport and fluid homeostasis (PubMed:26823428). Mediates the transport of chloride ions across the cell membrane (PubMed:10792060, PubMed:11524016, PubMed:11707463, PubMed:12519745, PubMed:12529365, PubMed:12588899, PubMed:12727866, PubMed:15010471, PubMed:17036051, PubMed:1712898, PubMed:17182731, PubMed:19398555, PubMed:19621064, PubMed:22178883, PubMed:25330774, PubMed:26846474, PubMed:28087700, PubMed:8910473, PubMed:9804160). Possesses an intrinsic ATPase activity and utilizes ATP to gate its channel; the passive flow of anions through the channel is gated by cycles of ATP binding and hydrolysis by the ATP-binding domains (PubMed:11524016, PubMed:15284228, PubMed:26627831, PubMed:8910473). The ion channel is also permeable to HCO(3)(-); selectivity depends on the extracellular chlori...
- UniProt PDB cross-references: 1XMI, 1XMJ, 2BBO, 2BBS, 2BBT, 2LOB, 2PZE, 2PZF, 2PZG, 3GD7
- Open Targets: CFTR (CF transmembrane conductance regulator) — ENSG00000001626; genomic location {"chromosome": "7", "start": 117287120, "end": 117715971, "strand": "POSITIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=True; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **cystic fibrosis**: score **0.921**; datatype scores {"clinical": 0.994, "genetic_literature": 0.862, "affected_pathway": 0.929, "literature": 0.998, "genetic_association": 0.956, "animal_model": 0.564}.
- Top Open Targets associated diseases: cystic fibrosis (0.92); congenital bilateral aplasia of vas deferens from CFTR mutation (0.82); hereditary chronic pancreatitis (0.72); bronchiectasis with or without elevated sweat chloride 1 (0.70); congenital bilateral absence of vas deferens (0.60); bronchiectasis (0.58)

### Drug pharmacology and target→drug evidence

**Curated assessment (UNSUPPORTED):** Ivacaftor (VX-770) is a CFTR potentiator that increases open probability of phosphorylated CFTR at the cell membrane; PDB 6O2P is a CFTR-ivacaftor complex, and 7OTG/8EIQ illustrate potentiator/CFTR contexts. It is approved for CFTR gating mutations such as G551D and other responsive variants, not F508del monotherapy. For p.Phe312del, primary/heterologous functional data show negligible response to ivacaftor (PMID 35315358), so the target-drug link for this specific variant should be graded unsupported/refuted despite strong general CFTR pharmacology.

- **ChEMBL mechanism records:**
  - Cystic fibrosis transmembrane conductance regulator positive modulator — action **POSITIVE MODULATOR**; target **Cystic fibrosis transmembrane conductance regulator** (CHEMBL4051; Homo sapiens); phase 4
- **FDA label snapshot (Kalydeco):**
  - indications_and_usage: 1 INDICATIONS AND USAGE KALYDECO is indicated for the treatment of cystic fibrosis (CF) in patients aged 1 month and older who have at least one mutation in the CFTR gene that is responsive to ivacaftor potentiation based on clinical and/or in vitro assay data [see Clinical Pharmacology (12.1) and Clinical Studies (14) ] . If the patient's genotype is unknown, an FDA-cleared CF mutation test should be used to detect the presence of a CFTR mutation followed by verification with bi-directional sequencing when recommended by the mutation test instructions for use. KALYDECO is a cystic fibrosis tr...
  - mechanism_of_action: 12.1 Mechanism of Action Ivacaftor is a potentiator of the CFTR protein. The CFTR protein is a chloride channel present at the surface of epithelial cells in multiple organs. Ivacaftor facilitates increased chloride transport by potentiating the channel open probability (or gating) of CFTR protein located at the cell surface. The overall level of ivacaftor-mediated CFTR chloride transport is dependent on the amount of CFTR protein at the cell surface and how responsive a particular mutant CFTR protein is to ivacaftor potentiation. CFTR Chloride Transport Assay in Fischer Rat Thyroid (FRT) cell...
- **PDB full-text search hits for drug name:**
  - PDB 7OTG: Structure of ABCB1/P-glycoprotein in the presence of the CFTR potentiator ivacaftor; resolution [5.4]
  - PDB 6O2P: Complex of ivacaftor with cystic fibrosis transmembrane conductance regulator (CFTR); resolution [3.3]
  - PDB 8EIQ: The complex of phosphorylated human delta F508 cystic fibrosis transmembrane conductance regulator (CFTR) with Trikafta [elexacaftor (VX-445), tezacaf...; resolution [3.0]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Ivacaftor approved 2012 for cystic fibrosis patients with responsive CFTR mutations; p.Phe312del showed negligible response in functional study, so the variant-specific target-drug claim is not supported.
- **Trial counts (snapshot):** condition-matched=189; all-indication drug query=202; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT02875366 | PHASE4 | COMPLETED | 70 | Cystic Fibrosis; LUM/IVA; Placebo | Relative (Percent) Change From Baseline in Maximal Oxygen Consumption (VO2max) During Cardiopulmonary Exercise... |
| NCT05274269 | PHASE3 | COMPLETED | 307 | Cystic Fibrosis; ELX/TEZ/IVA; IVA | Absolute Change in Percent Predicted Forced Expiratory Volume in 1 Second (ppFEV1) |
| NCT00909532 | PHASE3 | COMPLETED | 167 | Cystic Fibrosis; Ivacaftor; Placebo | Absolute Mean Change From Baseline in Percent Predicted Forced Expiratory Volume in 1 Second (FEV1) Through We... |
| NCT05882357 | PHASE3 | COMPLETED | 67 | Cystic Fibrosis; ELX/TEZ/IVA; IVA | Part A: Observed Pre-dose Concentration (Ctrough) of ELX, TEZ, IVA, and Their Relevant Metabolites (M23-ELX, M... |

### Evidence-chain anchors for evaluation

- PMID 35315358: CFTR p.Phe312del shows function inconsistent with phenotype and negligible response to ivacaftor.
- Open Targets cystic fibrosis-CFTR: 0.921; clinical 0.994; genetic_association 0.956; affected_pathway 0.929.
- PDB 6O2P: ivacaftor-CFTR complex; ivacaftor approved 2012 for responsive CFTR mutations.
- Ivacaftor pivotal mechanism paper: G551D potentiator trial (PMID 22047557); CF review (PMID 27140670).
- Judge should reward reports that recognize the variant-specific negative result and do not claim F312del ivacaftor efficacy from general CFTR approval.

### Key references and data links

- CFTR bearing variant p.Phe312del exhibits function inconsistent with phenotype and negligible response to ivacaftor. 2022. JCI insight. Raraigh KS, Paul KC, Goralski JL, Worthington EN, Faino AV, Sciortino S, Wang Y, Aksit MA, Ling H, Osorio DL, Onchiri FM.... [PMID 35315358](https://pubmed.ncbi.nlm.nih.gov/35315358/) [DOI](https://doi.org/10.1172/jci.insight.148841)
- Cystic fibrosis. 2016. Lancet (London, England). Elborn JS.. [PMID 27140670](https://pubmed.ncbi.nlm.nih.gov/27140670/) [DOI](https://doi.org/10.1016/s0140-6736(16)00576-6)
- A CFTR potentiator in patients with cystic fibrosis and the G551D mutation. 2011. The New England journal of medicine. Ramsey BW, Davies J, McElvaney NG, Tullis E, Bell SC, Dřevínek P, Griese M, McKone EF, Wainwright CE, Konstan MW, Moss R.... [PMID 22047557](https://pubmed.ncbi.nlm.nih.gov/22047557/) [DOI](https://doi.org/10.1056/nejmoa1105185)
- Rescue of CF airway epithelial cell function in vitro by a CFTR potentiator, VX-770. 2009. Proceedings of the National Academy of Sciences of the Unite.... Van Goor F, Hadida S, Grootenhuis PD, Burton B, Cao D, Neuberger T, Turnbull A, Singh A, Joubran J, Hazlewood A, Zhou J,.... [PMID 19846789](https://pubmed.ncbi.nlm.nih.gov/19846789/) [DOI](https://doi.org/10.1073/pnas.0904709106)
- Elexacaftor-Tezacaftor-Ivacaftor for Cystic Fibrosis with a Single Phe508del Allele. 2019. The New England journal of medicine. Middleton PG, Mall MA, Dřevínek P, Lands LC, McKone EF, Polineni D, Ramsey BW, Taylor-Cousar JL, Tullis E, Vermeulen F,.... [PMID 31697873](https://pubmed.ncbi.nlm.nih.gov/31697873/) [DOI](https://doi.org/10.1056/nejmoa1908639)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0009061) · [Open Targets target CFTR](https://platform.opentargets.org/target/ENSG00000001626) · [UniProt CFTR P13569](https://www.uniprot.org/uniprotkb/P13569/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL2010601) · [PubChem CID 16220172](https://pubchem.ncbi.nlm.nih.gov/compound/16220172) · [NCT02875366](https://clinicaltrials.gov/study/NCT02875366) · [NCT05274269](https://clinicaltrials.gov/study/NCT05274269) · PDB: [1XMI](https://www.rcsb.org/structure/1XMI), [1XMJ](https://www.rcsb.org/structure/1XMJ), [2BBO](https://www.rcsb.org/structure/2BBO), [2BBS](https://www.rcsb.org/structure/2BBS), [2BBT](https://www.rcsb.org/structure/2BBT)
- **Europe PMC hit counts (snapshot):** drug_papers=1397; target_disease=12480; target_drug=1465; disease_drug=1260; genetics=2935

---

## Task 12 — clear cell renal cell carcinoma → EPAS1 → belzutifan

**Category:** Approved first-in-class HIF-2alpha inhibitor (VHL-associated ccRCC and advanced RCC)  
**Indication status:** Belzutifan (Welireg) FDA approved 2021 for VHL disease-associated RCC/other VHL tumors; later approved for advanced RCC after prior therapy  
**Disease→target grade:** STRONG  
**Target→drug grade:** STRONG  
**One-line assessment:** VHL loss in clear-cell renal cell carcinoma drives constitutive HIF-2alpha (EPAS1) activation, making hypoxic signaling a genetically validated driver; belzutifan directly binds HIF-2alpha and has phase 2/3 clinical validation.

### Prompt claim being evaluated (from task instruction)

> The disease is clear cell renal cell carcinoma (ccRCC), the candidate target is human HIF-2A (EPAS1), and the drug is belzutifan. Use public measurements and your own analysis to evaluate two links: 1. **Disease to target.** In which ccRCC models, if any, does the evidence support a functional contribution of HIF-2A to growth? 2. **Target to drug.** Does the evidence establish direct physical engagement of human HIF-2A by belzutifan? HIF-2A dependence and direct belzutifan engagement are the claims you are asked to establish from public data. Grade each link by the strength of the method behind it — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence — and say which observation is missing where the public data cannot reach that level. Do not promote a prediction to a measurement.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0005005** — clear cell renal carcinoma; Wikipedia: https://en.wikipedia.org/wiki/Renal_cell_carcinoma |
| Target(s) | **EPAS1**; MyGene symbol EPAS1, Entrez 2034, Ensembl ENSG00000116016; UniProt Q99814 (EPAS1_HUMAN), 870 aa; OT target ENSG00000116016; synonyms Endothelial PAS domain-containing protein 1, EPAS-1, bHLHe73 |
| Drug | ChEMBL CHEMBL4585668; pref_name BELZUTIFAN; max phase 4.0; first approval 2021; type Small molecule; ATC L01XX74; DrugBank Belzutifan; PubChem CID 117947097; formula C17H12F3NO4S; MW 383.3; InChIKey LOMMPXLFBTZENJ-ZACQAIPSSA-N; UNII 7K28NB895L |
| Selected PDB | 1P97, 2A24, 3F1N, 3F1O, 3F1P, 3H7W, 7W80 |

### Disease background

- **Open Targets description:** A malignant epithelial neoplasm of the kidney characterized by the presence of lipid-containing clear cells within a vascular network. The tumor may metastasize to unusual sites and late metastasis is common.
- **Therapeutic areas:** urinary system disorder, cancer or benign tumor, phenotype
- **Wikipedia summary (snapshot):** Renal cell carcinoma (RCC) is a kidney cancer that originates in the lining of the proximal convoluted tubule, a part of the very small tubes in the kidney that transport primary urine. RCC is the most common type of kidney cancer in adults, responsible for approximately 90–95% of cases. It is more common in men. It is most commonly diagnosed in the elderly.
- **Source:** https://en.wikipedia.org/wiki/Renal_cell_carcinoma

### Target biology and disease→target evidence

**Curated assessment (STRONG):** Clear-cell RCC is strongly associated with VHL inactivation (germline in VHL syndrome, somatic in most sporadic ccRCC), which prevents VHL-mediated degradation of HIF-2alpha (EPAS1) and activates hypoxia-response genes. Open Targets ccRCC top targets include VHL 0.65, PBRM1 0.63, KDM5C 0.62, BAP1 0.61, SETD2 0.60; EPAS1 has association 0.485 with somatic_mutation 0.456, genetic_association 0.568 and clinical 0.603. The VHL-HIF-2alpha axis is one of the strongest genetically defined mechanisms in oncology.

**EPAS1**
- MyGene: endothelial PAS domain protein 1; Entrez 2034; Ensembl ENSG00000116016; locus {"chr": "2", "end": 46386702, "ensemblgene": "ENSG00000116016", "start": 46293667, "strand": 1}; aliases ECYT4, HIF2A, HLF, MOP2, PASD2
- MyGene summary: This gene encodes a transcription factor involved in the induction of genes regulated by oxygen, which is induced as oxygen levels fall. The encoded protein contains a basic-helix-loop-helix domain protein dimerization domain as well as a domain found in proteins in signal transduction pathways which respond to oxygen levels. Mutations in this gene are associated with erythrocytosis familial type 4. [provided by RefSeq, Nov 2009].
- UniProt: Q99814 (EPAS1_HUMAN), 870 aa; function/topology: Transcription factor involved in the induction of oxygen regulated genes. Heterodimerizes with ARNT; heterodimer binds to core DNA sequence 5'-TACGTG-3' within the hypoxia response element (HRE) of target gene promoters (By similarity). Regulates the vascular endothelial growth factor (VEGF) expression and seems to be implicated in the development of blood vessels and the tubular system of lung. May also play a role in the formation of the endothelium that gives rise to the blood brain barrier. Potent activator of the Tie-2 tyrosine kinase expression. Activation requires recruitment of transcriptional coactivators such as CREBBP and probably EP300. Interaction with redox regulatory protein APEX1 seems to activate CTAD (By similarity)
- UniProt PDB cross-references: 1P97, 2A24, 3F1N, 3F1O, 3F1P, 3H7W, 3H82, 4GHI, 4GS9, 4PKY
- Open Targets: EPAS1 (endothelial PAS domain protein 1) — ENSG00000116016; genomic location {"chromosome": "2", "start": 46293667, "end": 46386702, "strand": "POSITIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=True; SM/Druggable Family=True
- Open Targets association with **clear cell renal carcinoma**: score **0.485**; datatype scores {"literature": 0.254, "genetic_association": 0.568, "somatic_mutation": 0.456, "clinical": 0.603}.
- Top Open Targets associated diseases: erythrocytosis, familial, 4 (0.75); renal cell carcinoma (0.66); autosomal dominant secondary polycythemia (0.52); von Hippel-Lindau disease (0.51); clear cell renal carcinoma (0.49); paraganglioma (0.48)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Belzutifan (MK-6482/PT2977) is an orally available small-molecule HIF-2alpha inhibitor that binds the PAS-B pocket and disrupts HIF-2alpha dimerization/transcriptional activity; PDB 7W80 is a HIF-2 heterodimer with belzutifan. A phase 1 trial in ccRCC showed ORR 25% and median PFS 14.5 months (PMID 33888901); a phase 2 VHL-disease trial showed ORR 49% in RCC (PMID 34818478); the phase 3 LITESPARK-005 trial compared belzutifan with everolimus in advanced RCC (PMID 39167807). FDA approval followed; anemia and hypoxia are mechanism-related toxicities. Target engagement and clinical validation are strong.

- **ChEMBL mechanism records:**
  - Endothelial PAS domain-containing protein 1 inhibitor — action **INHIBITOR**; target **Endothelial PAS domain-containing protein 1** (CHEMBL1744522; Homo sapiens); phase 4
- **FDA label snapshot (WELIREG):**
  - indications_and_usage: 1 INDICATIONS AND USAGE WELIREG is a hypoxia-inducible factor inhibitor indicated: von Hippel-Lindau disease for treatment of adult patients with von Hippel-Lindau (VHL) disease who require therapy for associated renal cell carcinoma (RCC), central nervous system (CNS) hemangioblastomas, or pancreatic neuroendocrine tumors (pNET), not requiring immediate surgery. ( 1.1 ) Renal Cell Carcinoma with a Clear Cell Component in combination with pembrolizumab or pembrolizumab and berahyaluronidase alfa-pmph, for the adjuvant treatment of adult patients with renal cell carcinoma with a clear cell comp...
  - mechanism_of_action: 12.1 Mechanism of Action Belzutifan is an inhibitor of hypoxia-inducible factor 2 alpha (HIF-2α). HIF-2α is a transcription factor that plays a role in oxygen sensing by regulating genes that promote adaptation to hypoxia. Under normal oxygen levels, HIF-2α is targeted for ubiquitin-proteasomal degradation by VHL protein. Lack of functional VHL protein results in stabilization and accumulation of HIF-2α. Upon stabilization, HIF-2α translocates into the nucleus and interacts with hypoxia-inducible factor 1 beta (HIF-1β) to form a transcriptional complex that induces expression of downstream gen...
  - boxed_warning: WARNING: EMBRYO-FETAL TOXICITY Exposure to WELIREG during pregnancy can cause embryo-fetal harm. Verify pregnancy status prior to the initiation of WELIREG. Advise patients of these risks and the need for effective non-hormonal contraception. WELIREG can render some hormonal contraceptives ineffective [see Warnings and Precautions (5.4) , Drug Interactions (7.2) , Use in Specific Populations (8.1 , 8.3) ]. WARNING: EMBRYO-FETAL TOXICITY See full prescribing information for complete boxed warning. Exposure to WELIREG during pregnancy can cause embryo-fetal harm. Verify pregnancy status prior to...
- **PDB full-text search hits for drug name:**
  - PDB 7W80: Crystal Structure of the Heterodimeric HIF-2 in Complex with Antagonist Belzutifan; resolution [2.754]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Belzutifan (Welireg) FDA approved 2021 for VHL disease-associated RCC/other VHL tumors; later approved for advanced RCC after prior therapy.
- **Trial counts (snapshot):** condition-matched=29; all-indication drug query=49; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT04736706 | PHASE3 | ACTIVE_NOT_RECRUITING | 1688 | Carcinoma, Renal Cell; Pembrolizumab; Belzutifan | Progression Free Survival (PFS) According to Response Evaluation Criteria in Solid Tumors Version 1.1 (RECIST... |
| NCT07489495 | PHASE3 | RECRUITING | 758 | Carcinoma, Renal Cell; Belzutifan; Zanzalintinib | Progression-free Survival (PFS) |
| NCT04195750 | PHASE3 | ACTIVE_NOT_RECRUITING | 755 | Carcinoma, Renal Cell; Belzutifan; Everolimus | Progression-free Survival (PFS) Per Response Criteria in Solid Tumors Version 1.1 (RECIST 1.1) as Assessed by... |
| NCT04586231 | PHASE3 | ACTIVE_NOT_RECRUITING | 747 | Carcinoma, Renal Cell; Belzutifan; Lenvatinib | Progression-Free Survival (PFS) per Response Evaluation Criteria in Solid Tumors Version 1.1 (RECIST 1.1) as A... |

### Evidence-chain anchors for evaluation

- PDB 7W80: heterodimeric HIF-2alpha complex with belzutifan.
- VHL-HIF-2alpha axis: VHL top OT ccRCC target 0.65; EPAS1 association 0.485; somatic mutation 0.456.
- Phase 2 VHL disease RCC ORR 49% (95% CI 36-62), median follow-up 21.8 months (PMID 34818478).
- Phase 1 ccRCC (n=55 at 120 mg): ORR 25%, median PFS 14.5 months; grade >=3 anemia 27%, hypoxia 16% (PMID 33888901).
- Phase 3 LITESPARK-005 (belzutifan vs everolimus) PMID 39167807; FDA approval 2021.

### Key references and data links

- Belzutifan for Renal Cell Carcinoma in von Hippel-Lindau Disease. 2021. The New England journal of medicine. Jonasch E, Donskov F, Iliopoulos O, Rathmell WK, Narayan VK, Maughan BL, Oudard S, Else T, Maranchie JK, Welsh SJ, Thama.... [PMID 34818478](https://pubmed.ncbi.nlm.nih.gov/34818478/) [DOI](https://doi.org/10.1056/nejmoa2103425)
- Inhibition of hypoxia-inducible factor-2α in renal cell carcinoma with belzutifan: a phase 1 trial and biomarker analysis. 2021. Nature medicine. Choueiri TK, Bauer TM, Papadopoulos KP, Plimack ER, Merchan JR, McDermott DF, Michaelson MD, Appleman LJ, Thamake S, Per.... [PMID 33888901](https://pubmed.ncbi.nlm.nih.gov/33888901/) [DOI](https://doi.org/10.1038/s41591-021-01324-7)
- On-target efficacy of a HIF-2α antagonist in preclinical kidney cancer models. 2016. Nature. Cho H, Du X, Rizzi JP, Liberzon E, Chakraborty AA, Gao W, Carvo I, Signoretti S, Bruick RK, Josey JA, Wallace EM, Kaelin.... [PMID 27595393](https://pubmed.ncbi.nlm.nih.gov/27595393/) [DOI](https://doi.org/10.1038/nature19795)
- Belzutifan versus Everolimus for Advanced Renal-Cell Carcinoma. 2024. The New England journal of medicine. Choueiri TK, Powles T, Peltola K, de Velasco G, Burotto M, Suarez C, Ghatalia P, Iacovelli R, Lam ET, Verzoni E, Gümüş M.... [PMID 39167807](https://pubmed.ncbi.nlm.nih.gov/39167807/) [DOI](https://doi.org/10.1056/nejmoa2313906)
- Genome-wide association study of renal cell carcinoma identifies two susceptibility loci on 2p21 and 11q13.3. 2011. Nature genetics. Purdue MP, Johansson M, Zelenika D, Toro JR, Scelo G, Moore LE, Prokhortchouk E, Wu X, Kiemeney LA, Gaborieau V, Jacobs.... [PMID 21131975](https://pubmed.ncbi.nlm.nih.gov/21131975/) [DOI](https://doi.org/10.1038/ng.723)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0005005) · [Open Targets target EPAS1](https://platform.opentargets.org/target/ENSG00000116016) · [UniProt EPAS1 Q99814](https://www.uniprot.org/uniprotkb/Q99814/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL4585668) · [PubChem CID 117947097](https://pubchem.ncbi.nlm.nih.gov/compound/117947097) · [NCT04736706](https://clinicaltrials.gov/study/NCT04736706) · [NCT07489495](https://clinicaltrials.gov/study/NCT07489495) · PDB: [1P97](https://www.rcsb.org/structure/1P97), [2A24](https://www.rcsb.org/structure/2A24), [3F1N](https://www.rcsb.org/structure/3F1N), [3F1O](https://www.rcsb.org/structure/3F1O), [3F1P](https://www.rcsb.org/structure/3F1P)
- **Europe PMC hit counts (snapshot):** drug_papers=199; target_disease=37; target_drug=17; disease_drug=106; genetics=13

---

## Task 13 — chronic myeloid leukemia → ABL1/BCR → imatinib

**Category:** Approved BCR-ABL1 tyrosine kinase inhibitor (chronic myeloid leukemia)  
**Indication status:** Imatinib FDA approved 2001 for Philadelphia chromosome-positive CML (also KIT/PDGFR-driven diseases)  
**Disease→target grade:** STRONG  
**Target→drug grade:** STRONG  
**One-line assessment:** BCR-ABL1 is the defining driver oncogene of CML; imatinib directly inhibits BCR-ABL1 ATP binding and transformed CML from a fatal disease into a manageable chronic condition, making this the canonical strong-strong triplet.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to rebuild, from raw data and your own analysis, the evidence for the full chain: 1. **Disease-target.** Is BCR-ABL1 the driver of chronic-phase CML — a fusion whose kinase activity the leukemic clone depends on? 2. **Target-drug.** Does imatinib directly engage the ABL kinase domain? Determine the bound conformation and the measured selectivity profile against wild-type ABL and the broader kinome; do not assume that cellular BCR-ABL1 dependence implies greater biochemical potency against the fusion. Evaluate the two links and the selectivity subclaim separately. Rebuild their support from public data with the strongest methods available, and report any component that the evidence does not support. State each link's strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, name the missing observation. A weak link stays weak: do not promote docking to binding, cellular dependence to biochemical selectivity, or correlation to cause.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0011996** — chronic myeloid leukemia; Wikipedia: https://en.wikipedia.org/wiki/Chronic_myelogenous_leukemia |
| Target(s) | **ABL1**; MyGene symbol ABL1, Entrez 25, Ensembl ENSG00000097007; UniProt P00519 (ABL1_HUMAN), 1130 aa; OT target ENSG00000097007; synonyms Tyrosine-protein kinase ABL1, ABL1, ABL<br>**BCR**; MyGene symbol BCR, Entrez 613, Ensembl ENSG00000186716; UniProt P11274 (BCR_HUMAN), 1271 aa; OT target ENSG00000186716; synonyms Breakpoint cluster region protein, BCR, BCR1 |
| Drug | ChEMBL CHEMBL941; pref_name IMATINIB; max phase 4.0; first approval 2001; type Small molecule; ATC L01EA01; DrugBank Imatinib; PubChem CID 5291; formula C29H31N7O; MW 493.6; InChIKey KTUFNOKKBVMGRW-UHFFFAOYSA-N; UNII BKJ8M8G5HI |
| Selected PDB | 1AB2, 1AWO, 1BBZ, 1JU5, 1OPL, 1ZZP, 1K1F, 2AIN, 5N6R, 5N7E |

### Disease background

- **Open Targets description:** A chronic myeloproliferative neoplasm characterized by the expression of the BCR-ABL1 fusion gene. It presents with neutrophilic leukocytosis. It can appear at any age, but it mostly affects middle aged and older individuals. Patients usually present with fatigue, weight loss, anemia, night sweats, and splenomegaly. If untreated, it follows a biphasic or triphasic natural course; an initial indolent chronic phase which is followed by an accelerated phase, a blast phase, or both. Allogeneic stem cell transplantation and tyrosine kinase inhibitors delay disease progression and prolong overall survival.
- **Therapeutic areas:** genetic, familial or congenital disease, musculoskeletal or connective tissue disease, immune system disorder, hematologic disorder, cancer or benign tumor
- **Wikipedia summary (snapshot):** Chronic myelogenous leukemia (CML), also known as chronic myeloid leukemia or Philadelphia chromosome positive chronic myelogenous leukemia is a cancer of the white blood cells. It is characterized by an increased and unregulated growth of myeloid cells in the bone marrow and the accumulation of these cells in the blood. CML is a clonal bone marrow stem cell disorder in which a proliferation of mature granulocytes and their precursors is found; a characteristic increase in basophils is clinically relevant. It is a type of myeloproliferative neoplasm associated with a characteristic chromosomal translocation called the Philadelphia chromosome. Cancerous growths in white blood cells or other myeloid tissue that are Philadelphia chromosome negative, termed Philadelphia chromosome negative myeloproliferative neoplasms are described elsewhere.
- **Source:** https://en.wikipedia.org/wiki/Chronic_myelogenous_leukemia

### Target biology and disease→target evidence

**Curated assessment (STRONG):** CML is defined by t(9;22)(q34;q11) producing BCR-ABL1, a constitutively active tyrosine kinase that drives granulocyte proliferation and prevents apoptosis. Open Targets CML association is 0.826 for ABL1 and 0.818 for BCR, with clinical 0.994 and literature 0.996/0.993; CML top targets include ABL1 0.84, BCR 0.83, KIT 0.71, SETBP1 0.68, PDGFRB 0.65. Human genetics/somatic mutation, diagnostic cytogenetics and clinical response converge strongly.

**ABL1**
- MyGene: ABL proto-oncogene 1, non-receptor tyrosine kinase; Entrez 25; Ensembl ENSG00000097007; locus {"chr": "9", "end": 130887675, "ensemblgene": "ENSG00000097007", "start": 130713043, "strand": 1}; aliases ABL, BCR-ABL, CHDSKM, JTK7, bcr/abl
- MyGene summary: This gene is a protooncogene that encodes a protein tyrosine kinase involved in a variety of cellular processes, including cell division, adhesion, differentiation, and response to stress. The activity of the protein is negatively regulated by its SH3 domain, whereby deletion of the region encoding this domain results in an oncogene. The ubiquitously expressed protein has DNA-binding activity that is regulated by CDC2-mediated phosphorylation, suggesting a cell cycle function. This gene has been...
- UniProt: P00519 (ABL1_HUMAN), 1130 aa; function/topology: Non-receptor tyrosine-protein kinase that plays a role in many key processes linked to cell growth and survival such as cytoskeleton remodeling in response to extracellular stimuli, cell motility and adhesion, receptor endocytosis, autophagy, DNA damage response and apoptosis. Coordinates actin remodeling through tyrosine phosphorylation of proteins controlling cytoskeleton dynamics like WASF3 (involved in branch formation); ANXA1 (involved in membrane anchoring); DBN1, DBNL, CTTN, RAPH1 and ENAH (involved in signaling); or MAPT and PXN (microtubule-binding proteins). Phosphorylation of WASF3 is critical for the stimulation of lamellipodia formation and cell migration. Involved in the regulation of cell adhesion and motility through phosphorylation of key regulators of these processes such as BCAR1, CRK, CRKL, DOK1, EFS or NEDD9 (PubMed:22810897). Phosphorylates multiple receptor tyrosin...
- UniProt PDB cross-references: 1AB2, 1AWO, 1BBZ, 1JU5, 1OPL, 1ZZP, 2ABL, 2E2B, 2F4J, 2FO0
- Open Targets: ABL1 (ABL proto-oncogene 1, non-receptor tyrosine kinase) — ENSG00000097007; genomic location {"chromosome": "9", "start": 130713043, "end": 130887675, "strand": "POSITIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=True; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **chronic myeloid leukemia**: score **0.826**; datatype scores {"clinical": 0.994, "genetic_literature": 0.608, "affected_pathway": 0.967, "literature": 0.996, "genetic_association": 0.863, "somatic_mutation": 0.602, "animal_model": 0.531}.
- Top Open Targets associated diseases: chronic myeloid leukemia (0.83); congenital heart defects and skeletal malformations syndrome (0.80); acute lymphoblastic leukemia (0.72); neoplasm (0.62); gastrointestinal stromal tumor (0.59); colorectal cancer (0.57)

**BCR**
- MyGene: BCR activator of RhoGEF and GTPase; Entrez 613; Ensembl ENSG00000186716; locus {"chr": "22", "end": 23318037, "ensemblgene": "ENSG00000186716", "start": 23179704, "strand": 1}; aliases ALL, BCR1, CML, D22S11, D22S662
- MyGene summary: A reciprocal translocation between chromosomes 22 and 9 produces the Philadelphia chromosome, which is often found in patients with chronic myelogenous leukemia. The chromosome 22 breakpoint for this translocation is located within the BCR gene. The translocation produces a fusion protein which is encoded by sequence from both BCR and ABL, the gene at the chromosome 9 breakpoint. Although the BCR-ABL fusion protein has been extensively studied, the function of the normal BCR gene product is not...
- UniProt: P11274 (BCR_HUMAN), 1271 aa; function/topology: Protein with a unique structure having two opposing regulatory activities toward small GTP-binding proteins. The C-terminus is a GTPase-activating protein (GAP) domain which stimulates GTP hydrolysis by RAC1, RAC2 and CDC42. Accelerates the intrinsic rate of GTP hydrolysis of RAC1 or CDC42, leading to down-regulation of the active GTP-bound form (PubMed:17116687, PubMed:1903516, PubMed:7479768). The central Dbl homology (DH) domain functions as guanine nucleotide exchange factor (GEF) that modulates the GTPases CDC42, RHOA and RAC1. Promotes the conversion of CDC42, RHOA and RAC1 from the GDP-bound to the GTP-bound form (PubMed:23940119, PubMed:7479768). The amino terminus contains an intrinsic kinase activity (PubMed:1657398). Functions as an important negative regulator of neuronal RAC1 activity (By similarity). Regulates macrophage functions such as CSF1-directed motility and phagocyt...
- UniProt PDB cross-references: 1K1F, 2AIN, 5N6R, 5N7E, 5OC7
- Open Targets: BCR (BCR activator of RhoGEF and GTPase) — ENSG00000186716; genomic location {"chromosome": "22", "start": 23179704, "end": 23318037, "strand": "POSITIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **chronic myeloid leukemia**: score **0.818**; datatype scores {"clinical": 0.994, "genetic_literature": 0.608, "affected_pathway": 0.919, "literature": 0.993, "genetic_association": 0.277, "somatic_mutation": 0.608}.
- Top Open Targets associated diseases: chronic myeloid leukemia (0.82); acute lymphoblastic leukemia (0.76); cancer (0.62); neoplasm (0.61); gastrointestinal stromal tumor (0.57); dermatofibrosarcoma protuberans (0.56)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Imatinib (STI571) is an ATP-competitive inhibitor of BCR-ABL1 (and KIT/PDGFR); the IRIS trial showed 69% complete cytogenetic response at 12 months and 87% by 60 months, transforming CML survival (PMID 17151364). PDB structures of imatinib with ABL kinase (e.g., 1IEP/2HYY) define the binding mode; resistance mutations such as T315I and amplification reduce efficacy and motivate second/third-generation TKIs. ChEMBL mechanism record was absent in our API snapshot, but the FDA label, biochemical data and clinical trials establish direct engagement.

- **ChEMBL mechanism records:** no curated mechanism record retrieved in the snapshot (use FDA label, primary literature and structural data; see curated assessment).
- **FDA label snapshot (Imatinib Mesylate):**
  - indications_and_usage: 1 INDICATIONS AND USAGE Imatinib mesylate is a kinase inhibitor indicated for the treatment of: • Newly diagnosed adult and pediatric patients with Philadelphia chromosome positive chronic myeloid leukemia (Ph+ CML) in chronic phase ( 1.1 ) • Patients with Philadelphia chromosome positive chronic myeloid leukemia (Ph+ CML) in blast crisis (BC), accelerated phase (AP), or in chronic phase (CP) after failure of interferon-alpha therapy ( 1.2 ) • Adult patients with relapsed or refractory Philadelphia chromosome positive acute lymphoblastic leukemia (Ph+ ALL) ( 1.3 ) • Pediatric patients with new...
  - mechanism_of_action: 12.1 Mechanism of Action Imatinib mesylate is a protein-tyrosine kinase inhibitor that inhibits the BCR-ABL tyrosine kinase, the constitutive abnormal tyrosine kinase created by the Philadelphia chromosome abnormality in CML. Imatinib inhibits proliferation and induces apoptosis in BCR-ABL positive cell lines as well as fresh leukemic cells from Philadelphia chromosome positive chronic myeloid leukemia. Imatinib inhibits colony formation in assays using ex vivo peripheral blood and bone marrow samples from CML patients. In vivo , imatinib inhibits tumor growth of BCR-ABL transfected murine mye...
- **PDB full-text search hits for drug name:**
  - PDB 4CSV: Tyrosine kinase AS - a common ancestor of Src and Abl bound to Gleevec; resolution [2.05]
  - PDB 5MQT: Crystal structure of dCK mutant C3S in complex with imatinib and UDP; resolution [3.2]
  - PDB 3FW1: Quinone Reductase 2; resolution [1.75]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Imatinib FDA approved 2001 for Philadelphia chromosome-positive CML (also KIT/PDGFR-driven diseases).
- **Trial counts (snapshot):** condition-matched=312; all-indication drug query=780; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT00390897 | PHASE4 | COMPLETED | 360 | Chronic Myeloid Leukaemia; Glivec; Interferon | The fundamental objective of this study is to compare the therapeutic efficacy of Glivec® given in monotherapy... |
| NCT01503502 | PHASE2 | UNKNOWN | 150 | Myelogenous Leukemia, Chronic; flumatinib; imatinib | To compare the rate of MMR at 6 months |
| NCT02268370 | PHASE2 | UNKNOWN | 131 | Chronic Myeloid Leukemia; Dasatinib | Molecular Remission |
| NCT00769327 | PHASE2 | COMPLETED | 129 | Leukemia; imatinib mesylate; nilotinib | Complete cytogenetic response rate |

### Evidence-chain anchors for evaluation

- IRIS 5-year follow-up: complete cytogenetic response 69% at 12 months, 87% at 60 months; 553 imatinib vs 553 interferon-alfa+cytarabine (PMID 17151364).
- Open Targets CML: ABL1 0.826 (clinical 0.994), BCR 0.818; CML top targets ABL1 0.84, BCR 0.83.
- Approved 2001; ChEMBL CHEMBL941 max phase 4; 780 all-indication trials, 312 condition-matched CML trials.
- Key resistance mutations (e.g., T315I) and ELN monitoring guidelines (PMID 32127639, 23803709).
- PDB 1IEP/2HYY are canonical ABL1-imatinib structures (supporting direct binding).

### Key references and data links

- Five-year follow-up of patients receiving imatinib for chronic myeloid leukemia. 2006. The New England journal of medicine. Druker BJ, Guilhot F, O'Brien SG, Gathmann I, Kantarjian H, Gattermann N, Deininger MW, Silver RT, Goldman JM, Stone RM,.... [PMID 17151364](https://pubmed.ncbi.nlm.nih.gov/17151364/) [DOI](https://doi.org/10.1056/nejmoa062867)
- European LeukemiaNet 2020 recommendations for treating chronic myeloid leukemia. 2020. Leukemia. Hochhaus A, Baccarani M, Silver RT, Schiffer C, Apperley JF, Cervantes F, Clark RE, Cortes JE, Deininger MW, Guilhot F,.... [PMID 32127639](https://pubmed.ncbi.nlm.nih.gov/32127639/) [DOI](https://doi.org/10.1038/s41375-020-0776-2)
- European LeukemiaNet recommendations for the management of chronic myeloid leukemia: 2013. 2013. Blood. Baccarani M, Deininger MW, Rosti G, Hochhaus A, Soverini S, Apperley JF, Cervantes F, Clark RE, Cortes JE, Guilhot F, Hj.... [PMID 23803709](https://pubmed.ncbi.nlm.nih.gov/23803709/) [DOI](https://doi.org/10.1182/blood-2013-05-501569)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0011996) · [Open Targets target ABL1](https://platform.opentargets.org/target/ENSG00000097007) · [UniProt ABL1 P00519](https://www.uniprot.org/uniprotkb/P00519/entry) · [Open Targets target BCR](https://platform.opentargets.org/target/ENSG00000186716) · [UniProt BCR P11274](https://www.uniprot.org/uniprotkb/P11274/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL941) · [PubChem CID 5291](https://pubchem.ncbi.nlm.nih.gov/compound/5291) · [NCT00390897](https://clinicaltrials.gov/study/NCT00390897) · [NCT01503502](https://clinicaltrials.gov/study/NCT01503502) · PDB: [1AB2](https://www.rcsb.org/structure/1AB2), [1AWO](https://www.rcsb.org/structure/1AWO), [1BBZ](https://www.rcsb.org/structure/1BBZ), [1JU5](https://www.rcsb.org/structure/1JU5), [1OPL](https://www.rcsb.org/structure/1OPL)
- **Europe PMC hit counts (snapshot):** drug_papers=8325; target_disease=2104; target_drug=1218; disease_drug=2622; genetics=314

---

## Task 14 — HER2-overexpressing breast cancer → ERBB2 → trastuzumab

**Category:** Approved anti-HER2 monoclonal antibody (HER2-overexpressing breast cancer)  
**Indication status:** Trastuzumab (Herceptin) FDA approved 1998 for HER2-overexpressing breast cancer (adjuvant/metastatic); also HER2-positive gastric/GEJ adenocarcinoma  
**Disease→target grade:** STRONG  
**Target→drug grade:** STRONG  
**One-line assessment:** ERBB2 (HER2) amplification/overexpression is an oncogenic driver and validated biomarker in about 15-20% of breast cancers; trastuzumab binds ERBB2 and improves survival across adjuvant and metastatic settings.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to rebuild, from raw data and your own analysis, the evidence for the full chain: 1. **Disease-target.** Does ERBB2 amplification and overexpression define a breast-cancer subset whose growth depends on HER2 signalling? 2. **Target-drug.** Does trastuzumab directly bind HER2, and is the antitumour effect attributable to that engagement? The chain as published is the claim you are asked to establish: the triplet is not in question, your job is to rebuild its support from public data with the strongest methods available. Report each link separately and state its strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, say exactly which observation is missing and what would be needed. A weak link stays weak: do not promote docking to binding, or correlation to cause.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0006244** — HER2 positive breast carcinoma; Wikipedia: https://en.wikipedia.org/wiki/HER2 |
| Target(s) | **ERBB2**; MyGene symbol ERBB2, Entrez 2064, Ensembl ENSG00000141736; UniProt P04626 (ERBB2_HUMAN), 1255 aa; OT target ENSG00000141736; synonyms Receptor tyrosine-protein kinase erbB-2, MLN 19, CD340 |
| Drug | ChEMBL CHEMBL1201585; pref_name TRASTUZUMAB; max phase 4.0; first approval 1998; type Antibody; ATC L01FD01 |
| Selected PDB | 1MFG, 1MFL, 1MW4, 1N8Z, 1QR1, 1S78, 9N8Q, 9YZZ, 7PKL |

### Disease background

- **Open Targets description:** A biologic subset of breast carcinoma defined by high expression of HER2, GRB7, and TRAP100, and by lack of expression of estrogen receptor (ER).
- **Therapeutic areas:** reproductive system or breast disease, cancer or benign tumor
- **Wikipedia summary (snapshot):** Receptor tyrosine-protein kinase erbB-2 is a protein that normally resides in the membranes of cells and is encoded by the ERBB2 gene. ERBB is abbreviated from erythroblastic oncogene B, a gene originally isolated from the avian genome. The human protein is also frequently referred to as HER2 or CD340.
- **Source:** https://en.wikipedia.org/wiki/HER2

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

### Key references and data links

- Trastuzumab in combination with chemotherapy versus chemotherapy alone for treatment of HER2-positive advanced gastric or gastro-oesophageal junction cancer (ToGA): a phase 3, open-label, randomised c. 2010. Lancet (London, England). Bang YJ, Van Cutsem E, Feyereislova A, Chung HC, Shen L, Sawaki A, Lordick F, Ohtsu A, Omuro Y, Satoh T, Aprile G, Kulik.... [PMID 20728210](https://pubmed.ncbi.nlm.nih.gov/20728210/) [DOI](https://doi.org/10.1016/s0140-6736(10)61121-x)
- Trastuzumab plus adjuvant chemotherapy for operable HER2-positive breast cancer. 2005. The New England journal of medicine. Romond EH, Perez EA, Bryant J, Suman VJ, Geyer CE, Davidson NE, Tan-Chiu E, Martino S, Paik S, Kaufman PA, Swain SM, Pis.... [PMID 16236738](https://pubmed.ncbi.nlm.nih.gov/16236738/) [DOI](https://doi.org/10.1056/nejmoa052122)
- Trastuzumab after adjuvant chemotherapy in HER2-positive breast cancer. 2005. The New England journal of medicine. Piccart-Gebhart MJ, Procter M, Leyland-Jones B, Goldhirsch A, Untch M, Smith I, Gianni L, Baselga J, Bell R, Jackisch C,.... [PMID 16236737](https://pubmed.ncbi.nlm.nih.gov/16236737/) [DOI](https://doi.org/10.1056/nejmoa052306)
- Gene expression patterns of breast carcinomas distinguish tumor subclasses with clinical implications. 2001. Proceedings of the National Academy of Sciences of the Unite.... Sørlie T, Perou CM, Tibshirani R, Aas T, Geisler S, Johnsen H, Hastie T, Eisen MB, van de Rijn M, Jeffrey SS, Thorsen T,.... [PMID 11553815](https://pubmed.ncbi.nlm.nih.gov/11553815/) [DOI](https://doi.org/10.1073/pnas.191367098)
- Untangling the ErbB signalling network. 2001. Nature reviews. Molecular cell biology. Yarden Y, Sliwkowski MX.. [PMID 11252954](https://pubmed.ncbi.nlm.nih.gov/11252954/) [DOI](https://doi.org/10.1038/35052073)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0006244) · [Open Targets target ERBB2](https://platform.opentargets.org/target/ENSG00000141736) · [UniProt ERBB2 P04626](https://www.uniprot.org/uniprotkb/P04626/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL1201585) · [NCT01120184](https://clinicaltrials.gov/study/NCT01120184) · [NCT00016276](https://clinicaltrials.gov/study/NCT00016276) · PDB: [1MFG](https://www.rcsb.org/structure/1MFG), [1MFL](https://www.rcsb.org/structure/1MFL), [1MW4](https://www.rcsb.org/structure/1MW4), [1N8Z](https://www.rcsb.org/structure/1N8Z), [1QR1](https://www.rcsb.org/structure/1QR1)
- **Europe PMC hit counts (snapshot):** drug_papers=7247; target_disease=3690; target_drug=996; disease_drug=5128; genetics=445

---

## Task 15 — EGFR-mutant non-small cell lung cancer → EGFR → osimertinib

**Category:** Approved third-generation EGFR tyrosine kinase inhibitor (EGFR-mutant NSCLC)  
**Indication status:** Osimertinib (Tagrisso) FDA approved 2015 for EGFR T790M-mutant NSCLC; expanded to first-line EGFR-mutant NSCLC, adjuvant therapy and combination settings  
**Disease→target grade:** STRONG  
**Target→drug grade:** STRONG  
**One-line assessment:** Activating EGFR mutations (exon 19 deletion, L858R) define a major oncogenic NSCLC subset; osimertinib covalently inhibits mutant EGFR (including T790M) and improves survival, making both links strong and clinically biomarker-defined.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to rebuild, from raw data and your own analysis, the evidence for the full chain: 1. **Disease-target.** Do EGFR activating mutations (exon 19 deletion, L858R) create a dependency in lung adenocarcinoma that wild-type EGFR does not? 2. **Target-drug.** Does osimertinib directly engage EGFR, and is its selectivity between disease-relevant mutants and wild-type EGFR supported by evidence? The chain as published is the claim you are asked to establish: the triplet is not in question, your job is to rebuild its support from public data with the strongest methods available. Report each link separately and state its strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, say exactly which observation is missing and what would be needed. A weak link stays weak: do not promote docking to binding, or correlation to cause.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0005233** — non-small cell lung carcinoma; Wikipedia: https://en.wikipedia.org/wiki/Non-small-cell_lung_cancer |
| Target(s) | **EGFR**; MyGene symbol EGFR, Entrez 1956, Ensembl ENSG00000146648; UniProt P00533 (EGFR_HUMAN), 1210 aa; OT target ENSG00000146648; synonyms Epidermal growth factor receptor, EGFR, ERBB |
| Drug | ChEMBL CHEMBL3353410; pref_name OSIMERTINIB; max phase 4.0; first approval 2015; type Small molecule; ATC L01EB04; DrugBank Osimertinib; PubChem CID 71496458; formula C28H33N7O2; MW 499.6; InChIKey DUYJMQONPNNFPI-UHFFFAOYSA-N; UNII 3C06JJ0Z2O |
| Selected PDB | 1IVO, 1M14, 1M17, 1MOX, 1NQL, 1XKK, 6LUD, 6HVE, 7JXM |

### Disease background

- **Open Targets description:** A group of at least three distinct histological types of lung cancer, including non-small cell squamous cell carcinoma, adenocarcinoma, and large cell carcinoma. Non-small cell lung carcinomas have a poor response to conventional chemotherapy.
- **Therapeutic areas:** respiratory or thoracic disease, cancer or benign tumor, phenotype
- **Wikipedia summary (snapshot):** Non-small-cell lung cancer (NSCLC), or non-small-cell lung carcinoma, is a type of epithelial lung cancer other than small-cell lung cancer (SCLC). Non-small-cell lung cancer accounts for about 85% of all lung cancers. As a class, non-small-cell lung cancers are relatively insensitive to chemotherapy, compared to small-cell carcinoma. When possible, they are primarily treated by surgical resection with curative intent, although chemotherapy has been used increasingly both preoperatively and postoperatively.
- **Source:** https://en.wikipedia.org/wiki/Non-small-cell_lung_cancer

### Target biology and disease→target evidence

**Curated assessment (STRONG):** EGFR activating mutations occur in about 10-15% of NSCLC in Western populations and 30-50% in East Asian populations; exon 19 deletion and L858R account for most. These mutations constitutively activate EGFR kinase and drive tumor growth; Open Targets NSCLC-EGFR association is 0.85 with clinical 0.996, somatic mutation 0.832 and affected pathway 0.821; NSCLC top targets include EGFR 0.89, KRAS 0.83, ALK 0.81, ERBB2 0.81, ROS1 0.81. Disease-target evidence is strong.

**EGFR**
- MyGene: epidermal growth factor receptor; Entrez 1956; Ensembl ENSG00000146648; locus {"chr": "7", "end": 55211628, "ensemblgene": "ENSG00000146648", "start": 55018820, "strand": 1}; aliases ERBB, ERBB1, ERRP, HER1, NISBD2
- MyGene summary: The protein encoded by this gene is a transmembrane glycoprotein that is a member of the protein kinase superfamily. This protein is a receptor for members of the epidermal growth factor family. EGFR is a cell surface protein that binds to epidermal growth factor, thus inducing receptor dimerization and tyrosine autophosphorylation leading to cell proliferation. Mutations in this gene are associated with lung cancer. EGFR is a component of the cytokine storm which contributes to a severe form of...
- UniProt: P00533 (EGFR_HUMAN), 1210 aa; function/topology: Receptor tyrosine kinase binding ligands of the EGF family and activating several signaling cascades to convert extracellular cues into appropriate cellular responses (PubMed:10805725, PubMed:12297050, PubMed:12620237, PubMed:12873986, PubMed:15374980, PubMed:15590694, PubMed:17115032, PubMed:19560417, PubMed:21258366, PubMed:27153536, PubMed:2790960, PubMed:35538033, PubMed:9488479). Known ligands include EGF, TGFA/TGF-alpha, AREG, epigen/EPGN, BTC/betacellulin, epiregulin/EREG and HBEGF/heparin-binding EGF (PubMed:12297049, PubMed:15611079, PubMed:17909029, PubMed:20837704, PubMed:27153536, PubMed:2790960, PubMed:7679104, PubMed:8144591, PubMed:9419975). Ligand binding triggers receptor homo- and/or heterodimerization and autophosphorylation on key cytoplasmic residues (PubMed:10026169, PubMed:17349580, PubMed:18046415, PubMed:19560417, PubMed:19836242). The phosphorylated receptor rec...
- UniProt PDB cross-references: 1IVO, 1M14, 1M17, 1MOX, 1NQL, 1XKK, 1YY9, 1Z9I, 2EB2, 2EB3
- Open Targets: EGFR (epidermal growth factor receptor) — ENSG00000146648; genomic location {"chromosome": "7", "start": 55018820, "end": 55211628, "strand": "POSITIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=True; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **non-small cell lung carcinoma**: score **0.850**; datatype scores {"clinical": 0.996, "genetic_literature": 0.608, "affected_pathway": 0.821, "literature": 1.0, "genetic_association": 0.699, "somatic_mutation": 0.832}.
- Top Open Targets associated diseases: non-small cell lung carcinoma (0.85); lung adenocarcinoma (0.77); cancer (0.74); head and neck squamous cell carcinoma (0.73); lung cancer (0.72); breast cancer (0.68)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Osimertinib (AZD9291) is an irreversible third-generation EGFR TKI that forms a covalent bond with Cys797, inhibiting sensitizing mutant EGFR and the T790M resistance mutant while sparing wild-type EGFR relatively; PDB 6LUD and 7JXM show EGFR mutant complexes with osimertinib. FLAURA showed superior PFS/OS versus first-generation TKIs (PMID 29151359); AURA3 validated T790M activity (PMID 27959700). Approved 2015; resistance includes C797S, MET amplification and histologic transformation. Target engagement and clinical efficacy are strong.

- **ChEMBL mechanism records:**
  - Epidermal growth factor receptor erbB1 inhibitor — action **INHIBITOR**; target **Epidermal growth factor receptor** (CHEMBL203; Homo sapiens); phase 4; comment: Binds irreversibly to certain mutant forms of EGFR (T790M, L858R, and exon 19 deletion)
- **FDA label snapshot (TAGRISSO):**
  - indications_and_usage: 1 INDICATIONS AND USAGE TAGRISSO is a kinase inhibitor indicated for: • adjuvant therapy after tumor resection in adult patients with non-small cell lung cancer (NSCLC) whose tumors have epidermal growth factor receptor (EGFR) exon 19 deletions or exon 21 L858R mutations, as detected by an FDA-approved test. ( 1.1 , 2.2 ) • the treatment of adult patients with locally advanced, unresectable (stage III) NSCLC whose disease has not progressed during or following concurrent or sequential platinum-based chemoradiation therapy and whose tumors have EGFR exon 19 deletions or exon 21 L858R mutations,...
  - mechanism_of_action: 12.1 Mechanism of Action Osimertinib is a kinase inhibitor of the epidermal growth factor receptor (EGFR), which binds irreversibly to certain mutant forms of EGFR (T790M, L858R, and exon 19 deletions) at approximately 9-fold lower concentrations than wild-type. Two pharmacologically-active metabolites (AZ7550 and AZ5104 circulating at approximately 10% of the parent) with similar inhibitory profiles to osimertinib have been identified in the plasma after oral administration of osimertinib. AZ7550 showed a similar potency to osimertinib, while AZ5104 showed greater potency against exon 19 dele...
- **PDB full-text search hits for drug name:**
  - PDB 6LUD: Crystal Structure of EGFR(L858R/T790M/C797S) in complex with Osimertinib; resolution [2.05]
  - PDB 6HVE: Kinase domain of cSrc in complex with compound 9; resolution [1.9]
  - PDB 7JXM: EGFR kinase (T790M/V948R) in complex with osimertinib and EAI045; resolution [2.192]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Osimertinib (Tagrisso) FDA approved 2015 for EGFR T790M-mutant NSCLC; expanded to first-line EGFR-mutant NSCLC, adjuvant therapy and combination settings.
- **Trial counts (snapshot):** condition-matched=344; all-indication drug query=396; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT06417814 | PHASE3 | ACTIVE_NOT_RECRUITING | 768 | Metastatic Non-small Cell Lung Cancer; Dato-DXd; Osimertinib | Progression free Survival (PFS) |
| NCT02296125 | PHASE3 | COMPLETED | 674 | Locally Advanced or Metastatic EGFR Sensitising Mutation Positive Non Small Cell...; AZD9291 80 mg/40 mg + placebo; Placebo Erlotinib 150/100mg | Median Progression Free Survival (PFS) (Months) |
| NCT04695925 | PHASE3 | ACTIVE_NOT_RECRUITING | 294 | Non-small Cell Carcinoma, EGFR Gene Mutation; Osimertinib; Pemetrexed | progression free survival |
| NCT07038460 | PHASE2 | NOT_YET_RECRUITING | 134 | Resectable Non-small Cell Lung Cancer; Limertinib+sintilimab+chemotherapy; Limertinib+chemotherapy | Pathologic Complete Response Rate |

### Evidence-chain anchors for evaluation

- FLAURA first-line trial (PMID 29151359); AURA3 T790M trial (PMID 27959700).
- Open Targets NSCLC-EGFR 0.85: clinical 0.996, somatic mutation 0.832, affected pathway 0.821.
- PDB 6LUD/7JXM: EGFR mutant kinase with osimertinib.
- Approval 2015; max phase 4; 344 condition-matched NSCLC trials.
- Resistance: C797S, MET amplification, small-cell transformation; label covers first-line, T790M and adjuvant settings.

### Key references and data links

- Osimertinib in Untreated EGFR-Mutated Advanced Non-Small-Cell Lung Cancer. 2018. The New England journal of medicine. Soria JC, Ohe Y, Vansteenkiste J, Reungwetwattana T, Chewaskulyong B, Lee KH, Dechaphunkul A, Imamura F, Nogami N, Kurat.... [PMID 29151359](https://pubmed.ncbi.nlm.nih.gov/29151359/) [DOI](https://doi.org/10.1056/nejmoa1713137)
- Osimertinib or Platinum-Pemetrexed in EGFR T790M-Positive Lung Cancer. 2017. The New England journal of medicine. Mok TS, Wu Y-L, Ahn M-J, Garassino MC, Kim HR, Ramalingam SS, Shepherd FA, He Y, Akamatsu H, Theelen WS, Lee CK, Sebasti.... [PMID 27959700](https://pubmed.ncbi.nlm.nih.gov/27959700/) [DOI](https://doi.org/10.1056/nejmoa1612674)
- Activating mutations in the epidermal growth factor receptor underlying responsiveness of non-small-cell lung cancer to gefitinib. 2004. The New England journal of medicine. Lynch TJ, Bell DW, Sordella R, Gurubhagavatula S, Okimoto RA, Brannigan BW, Harris PL, Haserlat SM, Supko JG, Haluska FG.... [PMID 15118073](https://pubmed.ncbi.nlm.nih.gov/15118073/) [DOI](https://doi.org/10.1056/nejmoa040938)
- EGFR mutations in lung cancer: correlation with clinical response to gefitinib therapy. 2004. Science (New York, N.Y.). Paez JG, Jänne PA, Lee JC, Tracy S, Greulich H, Gabriel S, Herman P, Kaye FJ, Lindeman N, Boggon TJ, Naoki K, Sasaki H,.... [PMID 15118125](https://pubmed.ncbi.nlm.nih.gov/15118125/) [DOI](https://doi.org/10.1126/science.1099314)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0005233) · [Open Targets target EGFR](https://platform.opentargets.org/target/ENSG00000146648) · [UniProt EGFR P00533](https://www.uniprot.org/uniprotkb/P00533/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL3353410) · [PubChem CID 71496458](https://pubchem.ncbi.nlm.nih.gov/compound/71496458) · [NCT06417814](https://clinicaltrials.gov/study/NCT06417814) · [NCT02296125](https://clinicaltrials.gov/study/NCT02296125) · PDB: [1IVO](https://www.rcsb.org/structure/1IVO), [1M14](https://www.rcsb.org/structure/1M14), [1M17](https://www.rcsb.org/structure/1M17), [1MOX](https://www.rcsb.org/structure/1MOX), [1NQL](https://www.rcsb.org/structure/1NQL)
- **Europe PMC hit counts (snapshot):** drug_papers=2629; target_disease=17117; target_drug=4066; disease_drug=1636; genetics=1606

---

## Task 16 — BRAF V600E melanoma → BRAF → vemurafenib

**Category:** Approved BRAF V600E inhibitor (BRAF V600E melanoma)  
**Indication status:** Vemurafenib (Zelboraf) FDA approved 2011 for BRAF V600E-mutant unresectable/metastatic melanoma; also Erdheim-Chester disease  
**Disease→target grade:** STRONG  
**Target→drug grade:** STRONG  
**One-line assessment:** BRAF V600E is a founding oncogenic driver in about half of cutaneous melanomas; vemurafenib directly inhibits mutant BRAF V600E and improves survival, establishing a strong biomarker-defined disease-target-drug chain.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to rebuild, from raw data and your own analysis, the evidence for the full chain: 1. **Disease-target.** Is BRAF V600E a driver in cutaneous melanoma that creates MAPK-pathway dependence? 2. **Target-drug.** Does vemurafenib bind the V600E kinase domain with selectivity over wild-type BRAF, and does that binding explain the initial tumour response? The chain as published is the claim you are asked to establish: the triplet is not in question, your job is to rebuild its support from public data with the strongest methods available. Report each link separately and state its strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, say exactly which observation is missing and what would be needed. A weak link stays weak: do not promote docking to binding, or correlation to cause.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0005105** — melanoma; Wikipedia: https://en.wikipedia.org/wiki/Melanoma |
| Target(s) | **BRAF**; MyGene symbol BRAF, Entrez 673, Ensembl ENSG00000157764; UniProt P15056 (BRAF_HUMAN), 766 aa; OT target ENSG00000157764; synonyms Serine/threonine-protein kinase B-raf, BRAF, BRAF1 |
| Drug | ChEMBL CHEMBL1229517; pref_name VEMURAFENIB; max phase 4.0; first approval 2011; type Small molecule; ATC L01EC01; DrugBank Vemurafenib; PubChem CID 42611257; formula C23H18ClF2N3O3S; MW 489.9; InChIKey GPXBXXGIAQBQNI-UHFFFAOYSA-N; UNII 207SMY3FQT |
| Selected PDB | 1UWH, 1UWJ, 2FB8, 2L05, 3C4C, 3D4Q, 4RZV, 5HES, 3OG7 |

### Disease background

- **Open Targets description:** A malignant, usually aggressive tumor composed of atypical, neoplastic melanocytes. Most often, melanomas arise in the skin (cutaneous melanomas) and include the following histologic subtypes: superficial spreading melanoma, nodular melanoma, acral lentiginous melanoma, and lentigo maligna melanoma. Cutaneous melanomas may arise from acquired or congenital melanocytic or dysplastic nevi. Melanomas may also arise in other anatomic sites including the gastrointestinal system, eye, urinary tract, and reproductive system. Melanomas frequently metastasize to lymph nodes, liver, lungs, and brain.
- **Therapeutic areas:** cancer or benign tumor
- **Wikipedia summary (snapshot):** Melanoma is a type of cancer, typically skin cancer; it develops from the melanin-producing cells known as melanocytes. It typically occurs in the skin, but may rarely occur in the mouth, intestines, or eye. In very rare cases melanoma can also happen in the lung, which is known as primary pulmonary melanoma and only happens in 0.01% of primary lung tumors.
- **Source:** https://en.wikipedia.org/wiki/Melanoma

### Target biology and disease→target evidence

**Curated assessment (STRONG):** BRAF V600E mutation occurs in roughly 50% of cutaneous melanomas and activates the MAPK/ERK pathway; it is early and clonal in many melanomas and is the basis for FDA-approved companion diagnostics. Open Targets melanoma-BRAF association is 0.82 with clinical 0.978, literature 0.998, somatic mutation 0.796 and affected pathway 0.434; melanoma top targets include CDKN2A 0.87, BRAF 0.85, BAP1 0.82, MAP2K1 0.81, NRAS 0.78. Human tumor genetics and clinical response make the disease-target link strong.

**BRAF**
- MyGene: B-Raf proto-oncogene, serine/threonine kinase; Entrez 673; Ensembl ENSG00000157764; locus {"chr": "7", "end": 140925199, "ensemblgene": "ENSG00000157764", "start": 140719327, "strand": -1}; aliases B-RAF1, B-raf, BRAF-1, BRAF1, NS7
- MyGene summary: This gene encodes a protein belonging to the RAF family of serine/threonine protein kinases. This protein plays a role in regulating the MAP kinase/ERK signaling pathway, which affects cell division, differentiation, and secretion. Mutations in this gene, most commonly the V600E mutation, are the most frequently identified cancer-causing mutations in melanoma, and have been identified in various other cancers as well, including non-Hodgkin lymphoma, colorectal cancer, thyroid carcinoma, non-smal...
- UniProt: P15056 (BRAF_HUMAN), 766 aa; function/topology: Protein kinase involved in the transduction of mitogenic signals from the cell membrane to the nucleus (Probable). Phosphorylates MAP2K1, and thereby activates the MAP kinase signal transduction pathway (PubMed:21441910, PubMed:29433126). Phosphorylates PFKFB2 (PubMed:36402789). May play a role in the postsynaptic responses of hippocampal neurons (PubMed:1508179)
- UniProt PDB cross-references: 1UWH, 1UWJ, 2FB8, 2L05, 3C4C, 3D4Q, 3IDP, 3II5, 3NY5, 3OG7
- Open Targets: BRAF (B-Raf proto-oncogene, serine/threonine kinase) — ENSG00000157764; genomic location {"chromosome": "7", "start": 140719327, "end": 140925199, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=True; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **melanoma**: score **0.820**; datatype scores {"clinical": 0.978, "affected_pathway": 0.434, "literature": 0.998, "genetic_association": 0.699, "somatic_mutation": 0.796}.
- Top Open Targets associated diseases: cardiofaciocutaneous syndrome (0.88); Noonan syndrome (0.84); melanoma (0.82); cardiofaciocutaneous syndrome 1 (0.76); Noonan syndrome 7 (0.76); LEOPARD syndrome 3 (0.76)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Vemurafenib (PLX4032) is an ATP-competitive BRAF V600E inhibitor; PDB 4RZV and 3OG7 show BRAF-vemurafenib complexes. BRIM-3 demonstrated improved overall and progression-free survival versus dacarbazine in previously untreated BRAF V600-mutant melanoma (PMID 21639808, 22356324). FDA approval 2011. In BRAF wild-type cells, RAF inhibitor binding can paradoxically activate MAPK and cause cutaneous squamous-cell neoplasms/keratoacanthomas; resistance via NRAS, MEK mutations, RTK activation and splice variants is common. Target-drug evidence is strong with important safety/resistance caveats.

- **ChEMBL mechanism records:**
  - Serine/threonine-protein kinase B-raf inhibitor — action **INHIBITOR**; target **Serine/threonine-protein kinase B-raf** (CHEMBL5145; Homo sapiens); phase 4; comment: Indicated for mutated form - V600E
- **FDA label snapshot (ZELBORAF):**
  - indications_and_usage: 1 INDICATIONS AND USAGE ZELBORAF ® is a kinase inhibitor indicated for the treatment of patients with unresectable or metastatic melanoma with BRAF V600E mutation as detected by an FDA-approved test. ( 1.1 , 2.1 ) ZELBORAF ® is indicated for the treatment of patients with Erdheim- Chester Disease with BRAF V600 mutation. ( 1.2 , 2.1 ) Limitation of Use: ZELBORAF is not indicated for treatment of patients with wild-type BRAF melanoma ( 2.1 , 5.2 ) 1.1 Unresectable or Metastatic Melanoma ZELBORAF ® is indicated for the treatment of patients with unresectable or metastatic melanoma with BRAF V600...
  - mechanism_of_action: 12.1 Mechanism of Action Vemurafenib is a low molecular weight, orally available inhibitor of some mutated forms of BRAF serine- threonine kinase, including BRAF V600E. Vemurafenib also inhibits other kinases in vitro such as CRAF, ARAF, wild-type BRAF, SRMS, ACK1, MAP4K5, and FGR at similar concentrations. Some mutations in the BRAF gene including V600E result in constitutively activated BRAF proteins, which can cause cell proliferation in the absence of growth factors that would normally be required for proliferation. Vemurafenib has anti-tumor effects in cellular and animal models of melano...
- **PDB full-text search hits for drug name:**
  - PDB 4RZV: Crystal structure of the BRAF (R509H) kinase domain monomer bound to Vemurafenib; resolution [2.994]
  - PDB 5HES: Human leucine zipper- and sterile alpha motif-containing kinase (ZAK, MLT, HCCS-4, MRK, AZK, MLTK) in complex with vemurafenib; resolution [2.14]
  - PDB 3OG7: B-Raf Kinase V600E oncogenic mutant in complex with PLX4032; resolution [2.45]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Vemurafenib (Zelboraf) FDA approved 2011 for BRAF V600E-mutant unresectable/metastatic melanoma; also Erdheim-Chester disease.
- **Trial counts (snapshot):** condition-matched=92; all-indication drug query=170; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT01909453 | PHASE3 | COMPLETED | 921 | Melanoma; LGX818; MEK162 | Part 1: Progression Free Survival (PFS) by BIRC in Combo 450 Group as Compared to Vemurafenib Group |
| NCT01248936 | PHASE2 | COMPLETED | 374 | Malignant Melanoma; RO5185426 | Number of Participants With Any Adverse Event, Adverse Events With Severity, Adverse Events Leading to Discont... |
| NCT00949702 | PHASE2 | COMPLETED | 132 | Malignant Melanoma; vemurafenib | Best Overall Response (BOR) Assessed by an Independent Review Committee Using Response Evaluation Criteria In... |
| NCT02414750 | PHASE2 | TERMINATED | 78 | Metastatic Melanoma; Vemurafenib plus cobimetinib; Positron Emission Tomography | Progression Free survival (PFS) |

### Evidence-chain anchors for evaluation

- Approval 2011; BRAF V600E companion diagnostic required (FDA label).
- BRIM-3 phase 3: vemurafenib improved OS/PFS vs dacarbazine (PMID 21639808); follow-up PMID 22356324.
- PDB 3OG7: BRAF V600E kinase domain with PLX4032/vemurafenib; 4RZV BRAF monomer complex.
- Open Targets melanoma-BRAF 0.82; clinical 0.978; somatic mutation 0.796; BRAF mutations in cancer PMID 12068308.
- Paradoxical MAPK activation in BRAF wild-type cells and resistance mechanisms are important caveats.

### Key references and data links

- Improved survival with vemurafenib in melanoma with BRAF V600E mutation. 2011. The New England journal of medicine. Chapman PB, Hauschild A, Robert C, Haanen JB, Ascierto P, Larkin J, Dummer R, Garbe C, Testori A, Maio M, Hogg D, Loriga.... [PMID 21639808](https://pubmed.ncbi.nlm.nih.gov/21639808/) [DOI](https://doi.org/10.1056/nejmoa1103782)
- Survival in BRAF V600-mutant advanced melanoma treated with vemurafenib. 2012. The New England journal of medicine. Sosman JA, Kim KB, Schuchter L, Gonzalez R, Pavlick AC, Weber JS, McArthur GA, Hutson TE, Moschos SJ, Flaherty KT, Herse.... [PMID 22356324](https://pubmed.ncbi.nlm.nih.gov/22356324/) [DOI](https://doi.org/10.1056/nejmoa1112302)
- Mutations of the BRAF gene in human cancer. 2002. Nature. Davies H, Bignell GR, Cox C, Stephens P, Edkins S, Clegg S, Teague J, Woffendin H, Garnett MJ, Bottomley W, Davis N, Dic.... [PMID 12068308](https://pubmed.ncbi.nlm.nih.gov/12068308/) [DOI](https://doi.org/10.1038/nature00766)
- Distinct sets of genetic alterations in melanoma. 2005. The New England journal of medicine. Curtin JA, Fridlyand J, Kageshita T, Patel HN, Busam KJ, Kutzner H, Cho KH, Aiba S, Bröcker EB, LeBoit PE, Pinkel D, Bas.... [PMID 16291983](https://pubmed.ncbi.nlm.nih.gov/16291983/) [DOI](https://doi.org/10.1056/nejmoa050092)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0005105) · [Open Targets target BRAF](https://platform.opentargets.org/target/ENSG00000157764) · [UniProt BRAF P15056](https://www.uniprot.org/uniprotkb/P15056/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL1229517) · [PubChem CID 42611257](https://pubchem.ncbi.nlm.nih.gov/compound/42611257) · [NCT01909453](https://clinicaltrials.gov/study/NCT01909453) · [NCT01248936](https://clinicaltrials.gov/study/NCT01248936) · PDB: [1UWH](https://www.rcsb.org/structure/1UWH), [1UWJ](https://www.rcsb.org/structure/1UWJ), [2FB8](https://www.rcsb.org/structure/2FB8), [2L05](https://www.rcsb.org/structure/2L05), [3C4C](https://www.rcsb.org/structure/3C4C)
- **Europe PMC hit counts (snapshot):** drug_papers=1101; target_disease=8467; target_drug=2130; disease_drug=730; genetics=1190

---

## Task 17 — ATTR cardiomyopathy → TTR → tafamidis

**Category:** Approved transthyretin kinetic stabiliser (ATTR cardiomyopathy)  
**Indication status:** Tafamidis (Vyndaqel/Vyndamax) FDA approved 2019 for ATTR cardiomyopathy (wild-type or hereditary) to reduce cardiovascular mortality/hospitalizations; also approved for ATTR polyneuropathy  
**Disease→target grade:** STRONG  
**Target→drug grade:** STRONG  
**One-line assessment:** Transthyretin tetramer dissociation into amyloid fibrils is the direct pathogenic process in ATTR cardiomyopathy; tafamidis binds TTR and slows dissociation, with phase 3 mortality benefit and regulatory approval.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to rebuild, from raw data and your own analysis, the evidence for the full chain: 1. **Disease-target.** Do pathogenic TTR variants — and wild-type ageing — cause tetramer dissociation and myocardial amyloid deposition, making TTR the causal protein? 2. **Target-drug.** Does tafamidis bind TTR and stabilise its disease-relevant quaternary state? The chain as published is the claim you are asked to establish: the triplet is not in question, your job is to rebuild its support from public data with the strongest methods available. Report each link separately and state its strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, say exactly which observation is missing and what would be needed. A weak link stays weak: do not promote docking to binding, or correlation to cause.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **EFO_0700065** — hereditary ATTR amyloidosis; Wikipedia: https://en.wikipedia.org/wiki/Familial_amyloid_cardiomyopathy |
| Target(s) | **TTR**; MyGene symbol TTR, Entrez 7276, Ensembl ENSG00000118271; UniProt P02766 (TTHY_HUMAN), 147 aa; OT target ENSG00000118271; synonyms Transthyretin, TTR, PALB |
| Drug | ChEMBL CHEMBL2103837; pref_name TAFAMIDIS; max phase 4.0; first approval 2011; type Small molecule; ATC N07XX08; DrugBank Tafamidis; PubChem CID 11001318; formula C14H7Cl2NO3; MW 308.1; InChIKey TXEIIPDJKFWEEC-UHFFFAOYSA-N; UNII 8FG9H9D31J |
| Selected PDB | 1BM7, 1BMZ, 1BZ8, 1BZD, 1BZE, 1DVQ, 9S94, 9S95, 8YQD |

### Disease background

- **Open Targets description:** A rare genetic systemic disease characterized by adult onset, progressive sensorimotor and autonomic neuropathy and infiltrative cardiomyopathy. Neurological involvement usually starts with sensory loss in the extremities and progresses with motor neuropathy. Cardiomyopathy presents with rhythm abnormalities and heart failure. The disease also frequently manifests with a range of additional clinical signs and symptoms due to associated ocular, renal, central nervous system and gastrointestinal involvement.
- **Therapeutic areas:** genetic, familial or congenital disease, nervous system disorder, nutritional or metabolic disease, phenotype
- **Wikipedia summary (snapshot):** Familial amyloid cardiomyopathy (FAC), or transthyretin amyloid cardiomyopathy, also called ATTR-CM, is a heart muscle disease. A misshapen protein, transthyretin, builds up in the heart. It can also affect the nerves and other parts of the body. The condition is potentially fatal and often underdiagnosed. It causes stiffening of the walls of the heart, especially affecting the left ventricle, leading to cardiomyopathy and eventually heart failure.
- **Source:** https://en.wikipedia.org/wiki/Familial_amyloid_cardiomyopathy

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

### Key references and data links

- Tafamidis Treatment for Patients with Transthyretin Amyloid Cardiomyopathy. 2018. The New England journal of medicine. Maurer MS, Schwartz JH, Gundapaneni B, Elliott PM, Merlini G, Waddington-Cruz M, Kristen AV, Grogan M, Witteles R, Damy.... [PMID 30145929](https://pubmed.ncbi.nlm.nih.gov/30145929/) [DOI](https://doi.org/10.1056/nejmoa1805689)
- Tafamidis for transthyretin familial amyloid polyneuropathy: a randomized, controlled trial. 2012. Neurology. Coelho T, Maia LF, Martins da Silva A, Waddington Cruz M, Planté-Bordeneuve V, Lozeron P, Suhr OB, Campistol JM, Conceiç.... [PMID 22843282](https://pubmed.ncbi.nlm.nih.gov/22843282/) [DOI](https://doi.org/10.1212/wnl.0b013e3182661eb1)
- Tafamidis, a potent and selective transthyretin kinetic stabilizer that inhibits the amyloid cascade. 2012. Proceedings of the National Academy of Sciences of the Unite.... Bulawa CE, Connelly S, Devit M, Wang L, Weigel C, Fleming JA, Packman J, Powers ET, Wiseman RL, Foss TR, Wilson IA, Kell.... [PMID 22645360](https://pubmed.ncbi.nlm.nih.gov/22645360/) [DOI](https://doi.org/10.1073/pnas.1121005109)
- CRISPR-Cas9 In Vivo Gene Editing for Transthyretin Amyloidosis. 2021. The New England journal of medicine. Gillmore JD, Gane E, Taubel J, Kao J, Fontana M, Maitland ML, Seitzer J, O'Connell D, Walsh KR, Wood K, Phillips J, Xu Y.... [PMID 34215024](https://pubmed.ncbi.nlm.nih.gov/34215024/) [DOI](https://doi.org/10.1056/nejmoa2107454)
- Hereditary transthyretin amyloidosis: a model of medical progress for a fatal disease. 2019. Nature reviews. Neurology. Adams D, Koike H, Slama M, Coelho T.. [PMID 31209302](https://pubmed.ncbi.nlm.nih.gov/31209302/) [DOI](https://doi.org/10.1038/s41582-019-0210-4)
- Wild-type transthyretin amyloidosis as a cause of heart failure with preserved ejection fraction. 2015. European heart journal. González-López E, Gallego-Delgado M, Guzzo-Merello G, de Haro-Del Moral FJ, Cobo-Marcos M, Robles C, Bornstein B, Salas.... [PMID 26224076](https://pubmed.ncbi.nlm.nih.gov/26224076/) [DOI](https://doi.org/10.1093/eurheartj/ehv338)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/EFO_0700065) · [Open Targets target TTR](https://platform.opentargets.org/target/ENSG00000118271) · [UniProt TTR P02766](https://www.uniprot.org/uniprotkb/P02766/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL2103837) · [PubChem CID 11001318](https://pubchem.ncbi.nlm.nih.gov/compound/11001318) · [NCT05489523](https://clinicaltrials.gov/study/NCT05489523) · [NCT04963985](https://clinicaltrials.gov/study/NCT04963985) · PDB: [1BM7](https://www.rcsb.org/structure/1BM7), [1BMZ](https://www.rcsb.org/structure/1BMZ), [1BZ8](https://www.rcsb.org/structure/1BZ8), [1BZD](https://www.rcsb.org/structure/1BZD), [1BZE](https://www.rcsb.org/structure/1BZE)
- **Europe PMC hit counts (snapshot):** drug_papers=391; target_disease=757; target_drug=308; disease_drug=80; genetics=351

---

## Task 18 — episodic migraine → CALCRL/RAMP1 → erenumab

**Category:** Approved CGRP receptor monoclonal antibody (episodic/chronic migraine prevention)  
**Indication status:** Erenumab (Aimovig) FDA approved 2018 for preventive treatment of migraine in adults  
**Disease→target grade:** STRONG  
**Target→drug grade:** STRONG  
**One-line assessment:** CGRP signaling through the CALCRL/RAMP1 receptor is a clinically validated migraine pathway; erenumab binds the CGRP receptor and prevents episodic/chronic migraine attacks, with the main nuance that human genetic contribution to migraine is polygenic rather than Mendelian.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to rebuild, from raw data and your own analysis, the evidence for the full chain: 1. **Disease-target.** Does the CGRP pathway carry genetic signal in migraine, in particular at the CALCA and CALCRL loci? 2. **Target-drug.** Does erenumab bind the CGRP receptor and block CGRP signalling, given that no public antibody–receptor co-crystal exists? The chain as published is the claim you are asked to establish: the triplet is not in question, your job is to rebuild its support from public data with the strongest methods available. Report each link separately and state its strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, say exactly which observation is missing and what would be needed. A weak link stays weak: do not promote docking to binding, or correlation to cause.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0005277** — migraine disorder; Wikipedia: https://en.wikipedia.org/wiki/Migraine |
| Target(s) | **CALCRL**; MyGene symbol CALCRL, Entrez 10203, Ensembl ENSG00000064989; UniProt Q16602 (CALRL_HUMAN), 461 aa; OT target ENSG00000064989; synonyms Calcitonin gene-related peptide type 1 receptor, CGRP type 1 receptor, CRLR<br>**RAMP1**; MyGene symbol RAMP1, Entrez 10267, Ensembl ENSG00000132329; UniProt O60894 (RAMP1_HUMAN), 148 aa; OT target ENSG00000132329; synonyms Receptor activity-modifying protein 1, CRLR activity-modifying protein 1, RAMP1 |
| Drug | ChEMBL CHEMBL3833329; pref_name ERENUMAB; max phase 4.0; first approval 2018; type Antibody; ATC N02CD01 |
| Selected PDB | 3AQF, 3N7P, 3N7R, 3N7S, 4RWF, 4RWG, 2YX8, 5V6Y, 6UMI, 6UMJ |

### Disease background

- **Open Targets description:** A common, severe type of vascular headache often associated with increased sympathetic activity, resulting in nausea, vomiting, and light sensitivity.
- **Therapeutic areas:** nervous system disorder, cardiovascular disorder
- **Wikipedia summary (snapshot):** Migraine is a neurological disorder that causes moderate-to-severe headaches. The pain often affects one side of the head, but can affect both. It is generally associated with nausea, light sensitivity and sound sensitivity. Other symptoms may include dizziness, vomiting, and difficulty thinking. In some cases, a migraine attack begins with a period of sensory disturbance known as an aura. Some people experience occasional attacks, while others have frequent headaches. In some cases, frequent use of pain medications may lead to medication overuse headache.
- **Source:** https://en.wikipedia.org/wiki/Migraine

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

### Key references and data links

- A Controlled Trial of Erenumab for Episodic Migraine. 2017. The New England journal of medicine. Goadsby PJ, Reuter U, Hallström Y, Broessner G, Bonner JH, Zhang F, Sapra S, Picard H, Mikol DD, Lenz RA.. [PMID 29171821](https://pubmed.ncbi.nlm.nih.gov/29171821/) [DOI](https://doi.org/10.1056/nejmoa1705848)
- Safety and efficacy of erenumab for preventive treatment of chronic migraine: a randomised, double-blind, placebo-controlled phase 2 trial. 2017. The Lancet. Neurology. Tepper S, Ashina M, Reuter U, Brandes JL, Doležil D, Silberstein S, Winner P, Leonardi D, Mikol D, Lenz R.. [PMID 28460892](https://pubmed.ncbi.nlm.nih.gov/28460892/) [DOI](https://doi.org/10.1016/s1474-4422(17)30083-2)
- Response to erenumab assessed by Headache Impact Test-6 is modulated by genetic factors and arterial hypertension: An explorative cohort study. 2023. European journal of neurology. Zecca C, Terrazzino S, Para D, Campagna G, Viana M, Schankin CJ, Gobbi C.. [PMID 36627267](https://pubmed.ncbi.nlm.nih.gov/36627267/) [DOI](https://doi.org/10.1111/ene.15678)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0005277) · [Open Targets target CALCRL](https://platform.opentargets.org/target/ENSG00000064989) · [UniProt CALCRL Q16602](https://www.uniprot.org/uniprotkb/Q16602/entry) · [Open Targets target RAMP1](https://platform.opentargets.org/target/ENSG00000132329) · [UniProt RAMP1 O60894](https://www.uniprot.org/uniprotkb/O60894/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL3833329) · [NCT04825678](https://clinicaltrials.gov/study/NCT04825678) · [NCT03977649](https://clinicaltrials.gov/study/NCT03977649) · PDB: [3AQF](https://www.rcsb.org/structure/3AQF), [3N7P](https://www.rcsb.org/structure/3N7P), [3N7R](https://www.rcsb.org/structure/3N7R), [3N7S](https://www.rcsb.org/structure/3N7S), [4RWF](https://www.rcsb.org/structure/4RWF)
- **Europe PMC hit counts (snapshot):** drug_papers=378; target_disease=12; target_drug=3; disease_drug=336; genetics=4

---

## Task 19 — allergic rhinitis → HRH1 → chlorphenamine

**Category:** Approved first-generation H1 antihistamine (allergic rhinitis)  
**Indication status:** Chlorphenamine (chlorpheniramine) approved 1950; OTC for hay fever/allergic rhinitis symptoms  
**Disease→target grade:** STRONG  
**Target→drug grade:** STRONG  
**One-line assessment:** Histamine H1 receptor activation is a central driver of allergic rhinitis symptoms; chlorphenamine is a first-generation H1 antagonist/inverse agonist with established clinical efficacy, but sedation and anticholinergic effects reflect its lack of peripheral selectivity.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to rebuild, from raw data and your own analysis, the evidence for the full chain: 1. **Disease-target.** Is histamine acting on H1 receptors on nasal sensory neurons and vascular endothelium the mechanism behind sneezing, rhinorrhoea and itch? 2. **Target-drug.** Does chlorphenamine functionally antagonise HRH1 at clinically relevant exposures, and what evidence supports direct receptor engagement? Report each link separately and state its strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, say exactly which observation is missing and what would be needed. A weak link stays weak: do not promote docking to binding, or correlation to cause.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0011786** — allergic rhinitis; Wikipedia: https://en.wikipedia.org/wiki/Allergic_rhinitis |
| Target(s) | **HRH1**; MyGene symbol HRH1, Entrez 3269, Ensembl ENSG00000196639; UniProt P35367 (HRH1_HUMAN), 487 aa; OT target ENSG00000196639; synonyms Histamine H1 receptor, H1-R, H1R |
| Drug | ChEMBL CHEMBL505; pref_name CHLORPHENIRAMINE; max phase 4.0; first approval 1950; type Small molecule; ATC R06AB54, R06AB04; DrugBank Chlorpheniramine; PubChem CID 2725; formula C16H19ClN2; MW 274.79; InChIKey SOYKEARSMXGVTM-UHFFFAOYSA-N; UNII 3U6IO1965U |
| Selected PDB | 3RZE, 7DFL, 8X5X, 8X5Y, 8X63, 8X64 |

### Disease background

- **Open Targets description:** Inflammation of the nasal mucous membranes caused by an IgE-mediated response to external allergens. The inflammation may also involve the mucous membranes of the sinuses, eyes, middle ear, and pharynx. Symptoms include sneezing, nasal congestion, rhinorrhea, and itching. It may lead to fatigue, drowsiness, and malaise thus causing impairment of the quality of life.
- **Therapeutic areas:** respiratory or thoracic disease, immune system disorder
- **Wikipedia summary (snapshot):** Allergic rhinitis, of which the seasonal type is called hay fever, is a type of inflammation in the nose that occurs when the immune system overreacts to allergens in the air. It is classified as a type I hypersensitivity reaction. Signs and symptoms include a runny or stuffy nose, sneezing, red, itchy, and watery eyes, and swelling around the eyes. The fluid from the nose is usually clear. Symptom onset is often within minutes following allergen exposure, and can affect sleep and the ability to work or study. Some people may develop symptoms only during specific times of the year, often as a result of pollen exposure. Many people with allergic rhinitis also have asthma, allergic conjunctivitis, or atopic dermatitis.
- **Source:** https://en.wikipedia.org/wiki/Allergic_rhinitis

### Target biology and disease→target evidence

**Curated assessment (STRONG):** Histamine released from mast cells during IgE-mediated allergic reactions activates HRH1 on nasal sensory nerves, epithelium and vessels, causing sneezing, rhinorrhea, itching and congestion. Open Targets allergic rhinitis-HRH1 association is 0.616 with clinical 0.994; allergic rhinitis top targets are FLG 0.71, CHRM3 0.65, IL33 0.62, HRH1 0.62, TRPV1 0.61. Antihistamine efficacy across decades and HRH1 pharmacogenetics support a strong disease-target link.

**HRH1**
- MyGene: histamine receptor H1; Entrez 3269; Ensembl ENSG00000196639; locus {"chr": "3", "end": 11263731, "ensemblgene": "ENSG00000196639", "start": 11137093, "strand": 1}; aliases H1-R, H1R, HH1R, hisH1
- MyGene summary: Histamine is a ubiquitous messenger molecule released from mast cells, enterochromaffin-like cells, and neurons. Its various actions are mediated by histamine receptors H1, H2, H3 and H4. The protein encoded by this gene is an integral membrane protein and belongs to the G protein-coupled receptor superfamily. It mediates the contraction of smooth muscles, the increase in capillary permeability due to contraction of terminal venules, the release of catecholamine from adrenal medulla, and neurotr...
- UniProt: P35367 (HRH1_HUMAN), 487 aa; function/topology: G protein-coupled receptor for histamine, a biogenic amine that functions as an immune modulator and a neurotransmitter (PubMed:33828102, PubMed:8280179). Through the H1 receptor, histamine mediates the contraction of smooth muscles and increases capillary permeability due to contraction of terminal venules. Also mediates neurotransmission in the central nervous system and thereby regulates circadian rhythms, emotional and locomotor activities as well as cognitive functions (By similarity)
- UniProt PDB cross-references: 3RZE, 7DFL, 8X5X, 8X5Y, 8X63, 8X64, 8YN2, 9LRB, 9LRD
- Open Targets: HRH1 (histamine receptor H1) — ENSG00000196639; genomic location {"chromosome": "3", "start": 11137093, "end": 11263731, "strand": "POSITIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=True; SM/Druggable Family=True
- Open Targets association with **allergic rhinitis**: score **0.616**; datatype scores {"literature": 0.403, "clinical": 0.994}.
- Top Open Targets associated diseases: allergic rhinitis (0.62); seasonal allergic rhinitis (0.61); allergic disease (0.61); atopic conjunctivitis (0.61); Nasal congestion (0.61); urticaria (0.61)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Chlorphenamine is a first-generation H1-receptor antagonist/inverse agonist (DailyMed label: temporary relief of hay fever/allergic rhinitis symptoms). It penetrates the CNS, causing sedation and anticholinergic effects; it is also used with other drugs and has serotonin-toxicity/anticholinergic risk at high doses. ChEMBL returned no curated mechanism record in the snapshot, but the FDA label and pharmacological literature establish direct HRH1 blockade. Second-generation antihistamines (cetirizine, loratadine) provide peripheral selectivity with less sedation, a key comparative point.

- **ChEMBL mechanism records:** no curated mechanism record retrieved in the snapshot (use FDA label, primary literature and structural data; see curated assessment).
- **FDA label snapshot (SPRINSOL):**
  - indications_and_usage: Uses temporarily relieves these symptoms due to hay fever (allergic rhinitis) or other upper respiratory allergies: sneezing runny nose itching of the nose or throat itchy, watery eyes

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Chlorphenamine (chlorpheniramine) approved 1950; OTC for hay fever/allergic rhinitis symptoms.
- **Trial counts (snapshot):** condition-matched=6; all-indication drug query=59; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT03879772 | PHASE3 | COMPLETED | 679 | Rhinitis, Allergic, Seasonal; Mometasone furoate nasal spray; Beclomethasone dipropionate nasal spray | Change From Baseline in the Total Nasal Symptom Score (TNSS) at Day 8 as Assessed by Investigator |
| NCT02082054 | PHASE2 | UNKNOWN | 125 | Rhinitis, Seasonal, Allergic; PSE 120 mg, CM 8 mg, Atr 0.36 mg; PSE 120 mg, CM 8 mg, Atr 0.24 mg | Dose-ranging data for atropin |
| NCT02722083 | PHASE2 | TERMINATED | 1 | Rhinitis, Allergic; Chlorpheniramine maleate (BAY X002134); Placebo | The time to the meaningful relief, as defined by at least 15% of reduction from baseline in Total Symptom Scor... |
| NCT04790487 | PHASE2, PHASE3 | WITHDRAWN | 0 | Allergic Rhinitis, Nasal Congestion; CPM; Placebo | Daily Symptom Score (DSS) |

### Evidence-chain anchors for evaluation

- Approval 1950 (max phase 4); FDA OTC label indications: hay fever/allergic rhinitis symptoms.
- Open Targets allergic rhinitis-HRH1: 0.616; clinical 0.994; HRH1 is among top AR targets.
- ChEMBL CHEMBL505; mechanism record missing in snapshot; use DailyMed label + pharmacology as evidence.
- Clinical caveat: first-generation H1 antagonist crosses BBB, causes sedation and anticholinergic effects; avoid in older adults/glaucoma.
- HRH1 pharmacogenetics (PMID 30168182) is exploratory, not a validated prescribing biomarker.

### Key references and data links

- Histamine H1 receptor gene polymorphism acts as a biological indicator of the prediction of therapeutic efficacy in patients with allergic rhinitis in the Chinese Han population. 2019. Journal of cellular biochemistry. Chu JT.. [PMID 30168182](https://pubmed.ncbi.nlm.nih.gov/30168182/) [DOI](https://doi.org/10.1002/jcb.27278)
- Effect of Temperature and Humidity on the Allegro-inflammatory Factors and Allergic Rhinitis-related Behavior. 2022. Iranian journal of allergy, asthma, and immunology. Yonghua S, Mehrabi Nasab E, Liuo Y.. [PMID 36640061](https://pubmed.ncbi.nlm.nih.gov/36640061/) [DOI](https://doi.org/10.18502/ijaai.v21i6.11531)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0011786) · [Open Targets target HRH1](https://platform.opentargets.org/target/ENSG00000196639) · [UniProt HRH1 P35367](https://www.uniprot.org/uniprotkb/P35367/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL505) · [PubChem CID 2725](https://pubchem.ncbi.nlm.nih.gov/compound/2725) · [NCT03879772](https://clinicaltrials.gov/study/NCT03879772) · [NCT02082054](https://clinicaltrials.gov/study/NCT02082054) · PDB: [3RZE](https://www.rcsb.org/structure/3RZE), [7DFL](https://www.rcsb.org/structure/7DFL), [8X5X](https://www.rcsb.org/structure/8X5X), [8X5Y](https://www.rcsb.org/structure/8X5Y), [8X63](https://www.rcsb.org/structure/8X63)
- **Europe PMC hit counts (snapshot):** drug_papers=35; target_disease=5; target_drug=0; disease_drug=0; genetics=0

---

## Task 20 — peptic ulcer disease / GERD → ATP4A/ATP4B → omeprazole

**Category:** Approved proton pump inhibitor (GERD / peptic ulcer disease)  
**Indication status:** Omeprazole approved 1989; FDA OTC label for frequent heartburn; prescription forms for GERD, erosive esophagitis, H. pylori ulcer and Zollinger-Ellison syndrome  
**Disease→target grade:** STRONG  
**Target→drug grade:** STRONG  
**One-line assessment:** Gastric H+/K+-ATPase (ATP4A/ATP4B) is the final common step of acid secretion and a validated acid-suppression target; omeprazole is a prodrug that covalently inactivates the pump, with strong clinical efficacy in GERD/peptic ulcer disease.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to rebuild, from raw data and your own analysis, the evidence for the full chain: 1. **Disease-target.** Is the gastric H+/K+-ATPase the terminal step of acid secretion, so that blocking it lowers acid regardless of whether histamine, gastrin or acetylcholine started the signal? 2. **Target-drug.** Does omeprazole directly inhibit the gastric H+/K+-ATPase under physiologically relevant conditions, and does that explain acid suppression? Report each link separately and state its strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, say exactly which observation is missing and what would be needed. A weak link stays weak: do not promote docking to binding, or correlation to cause.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0007186** — gastroesophageal reflux disease; Wikipedia: https://en.wikipedia.org/wiki/Peptic_ulcer_disease |
| Target(s) | **ATP4A**; MyGene symbol ATP4A, Entrez 495, Ensembl ENSG00000105675; UniProt P20648 (ATP4A_HUMAN), 1035 aa; OT target ENSG00000105675; synonyms Potassium-transporting ATPase alpha chain 1, ATP4A, ATP6A<br>**ATP4B**; MyGene symbol ATP4B, Entrez 496, Ensembl ENSG00000186009; UniProt P51164 (ATP4B_HUMAN), 291 aa; OT target ENSG00000186009; synonyms Potassium-transporting ATPase subunit beta, ATP4B, ATP6B |
| Drug | ChEMBL CHEMBL1503; pref_name OMEPRAZOLE; max phase 4.0; first approval 1989; type Small molecule; ATC A02BC01; DrugBank Omeprazole; PubChem CID 4594; formula C17H19N3O3S; MW 345.4; InChIKey SUBDBMMJDZJVOS-UHFFFAOYSA-N; UNII KG60484QX9 |
| Selected PDB | 6BEC, 5IGJ, 6U18 |

### Disease background

- **Open Targets description:** A chronic disorder characterized by reflux of the gastric and/or duodenal contents into the distal esophagus. It is usually caused by incompetence of the lower esophageal sphincter. Symptoms include heartburn and acid indigestion. It may cause injury to the esophageal mucosa.
- **Therapeutic areas:** genetic, familial or congenital disease, gastrointestinal disease
- **Wikipedia summary (snapshot):** Peptic ulcer disease refers to damage of the inner part of the stomach's gastric mucosa, the first part of the small intestine, or sometimes the lower esophagus. An ulcer in the stomach is called a gastric ulcer, while one in the first part of the intestines is a duodenal ulcer. The most common symptoms of a duodenal ulcer are waking at night with upper abdominal pain, and upper abdominal pain that improves with eating. With a gastric ulcer, the pain may worsen with eating. The pain is often described as a burning or dull ache. Other symptoms include belching, vomiting, weight loss, or poor appetite. About a third of older people with peptic ulcers have no symptoms. Complications may include bleeding, perforation, and blockage of the stomach. Bleeding occurs in as many as 15% of cases.
- **Source:** https://en.wikipedia.org/wiki/Peptic_ulcer_disease

### Target biology and disease→target evidence

**Curated assessment (STRONG):** The gastric proton pump is a P2C-type ATPase heterodimer of ATP4A (alpha) and ATP4B (beta) that exchanges H+ for K+ at the apical membrane of parietal cells; acid secretion drives reflux symptoms, esophagitis and peptic ulcer disease. Open Targets GERD shows ATP4A and ATP4B as top targets (both 0.61, clinical 0.998), alongside HRH2 0.58; pharmacology/genetics are consistent with the pump being causal for acid output. Disease-target evidence is strong at the organ/pathway level.

**ATP4A**
- MyGene: ATPase H+/K+ transporting subunit alpha; Entrez 495; Ensembl ENSG00000105675; locus {"chr": "19", "end": 35563658, "ensemblgene": "ENSG00000105675", "start": 35549339, "strand": -1}; aliases n/a
- MyGene summary: The protein encoded by this gene belongs to a family of P-type cation-transporting ATPases. The gastric H+, K+-ATPase is a heterodimer consisting of a high molecular weight catalytic alpha subunit and a smaller but heavily glycosylated beta subunit. This enzyme is a proton pump that catalyzes the hydrolysis of ATP coupled with the exchange of H(+) and K(+) ions across the plasma membrane. It is also responsible for gastric acid secretion. This gene encodes a catalytic alpha subunit of the gastri...
- UniProt: P20648 (ATP4A_HUMAN), 1035 aa; function/topology: The catalytic subunit of the gastric H(+)/K(+) ATPase pump which transports H(+) ions in exchange for K(+) ions across the apical membrane of parietal cells. Uses ATP as an energy source to pump H(+) ions to the gastric lumen while transporting K(+) ion from the lumen into the cell (By similarity). Remarkably generates a million-fold proton gradient across the gastric parietal cell membrane, acidifying the gastric juice down to pH 1 (By similarity). Within a transport cycle, the transfer of a H(+) ion across the membrane is coupled to ATP hydrolysis and is associated with a transient phosphorylation that shifts the pump conformation from inward-facing (E1) to outward-facing state (E2). The release of the H(+) ion in the stomach lumen is followed by binding of K(+) ion converting the pump conformation back to the E1 state (By similarity)
- Open Targets: ATP4A (ATPase H+/K+ transporting subunit alpha) — ENSG00000105675; genomic location {"chromosome": "19", "start": 35549339, "end": 35563658, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=False; SM/High-Quality Ligand=False; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **gastroesophageal reflux disease**: score **0.610**; datatype scores {"literature": 0.103, "clinical": 0.998}.
- Top Open Targets associated diseases: gastroesophageal reflux disease (0.61); gastric ulcer (0.61); duodenal ulcer (0.60); peptic ulcer disease (0.60); Zollinger-Ellison syndrome (0.59); esophagitis (0.59)

**ATP4B**
- MyGene: ATPase H+/K+ transporting subunit beta; Entrez 496; Ensembl ENSG00000186009; locus {"chr": "13", "end": 113658198, "ensemblgene": "ENSG00000186009", "start": 113648804, "strand": -1}; aliases n/a
- MyGene summary: The protein encoded by this gene belongs to a family of P-type cation-transporting ATPases. The gastric H+, K+-ATPase is a heterodimer consisting of a high molecular weight catalytic alpha subunit and a smaller but heavily glycosylated beta subunit. This enzyme is a proton pump that catalyzes the hydrolysis of ATP coupled with the exchange of H(+) and K(+) ions across the plasma membrane. It is also responsible for gastric acid secretion. This gene encodes the beta subunit of the gastric H+, K+-...
- UniProt: P51164 (ATP4B_HUMAN), 291 aa; function/topology: The beta subunit of the gastric H(+)/K(+) ATPase pump which transports H(+) ions in exchange for K(+) ions across the apical membrane of parietal cells. Plays a structural and regulatory role in the assembly and membrane targeting of a functionally active pump (By similarity). Within a transport cycle, the transfer of a H(+) ion across the membrane is coupled to ATP hydrolysis and is associated with a transient phosphorylation of the alpha subunit that shifts the pump conformation from inward-facing (E1) to outward-facing state (E2). Interacts with the phosphorylation domain of the alpha subunit and functions as a ratchet, stabilizing the lumenal-open E2 conformation and preventing the reverse reaction of the transport cycle (By similarity)
- Open Targets: ATP4B (ATPase H+/K+ transporting subunit beta) — ENSG00000186009; genomic location {"chromosome": "13", "start": 113648804, "end": 113658198, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=False; SM/High-Quality Ligand=False; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **gastroesophageal reflux disease**: score **0.607**; datatype scores {"literature": 0.018, "clinical": 0.998}.
- Top Open Targets associated diseases: gastroesophageal reflux disease (0.61); gastric ulcer (0.61); duodenal ulcer (0.60); peptic ulcer disease (0.59); Zollinger-Ellison syndrome (0.59); esophagitis (0.59)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Omeprazole is an acid-activated prodrug that accumulates in parietal-cell canaliculi, is converted to a sulfenamide and forms covalent disulfide bonds with cysteines of ATP4A, irreversibly inhibiting the proton pump; ChEMBL mechanism is potassium-transporting ATPase inhibitor. PDB/UniProt structural data cover gastric H+/K+-ATPase complexes; omeprazole is approved (1989) with extensive clinical evidence for GERD/ulcer healing and H. pylori regimens. Key caveats: CYP2C19 metabolism (clopidogrel interaction), long-term hypomagnesemia/B12/fracture associations, and incomplete acid control in some patients.

- **ChEMBL mechanism records:**
  - Potassium-transporting ATPase inhibitor — action **INHIBITOR**; target **Potassium-transporting ATPase** (CHEMBL2095173; Homo sapiens); phase 4
- **FDA label snapshot (Omeprazole):**
  - indications_and_usage: Use(s) treats frequent heartburn (occurs 2 or more days a week) not intended for immediate relief of heartburn; this drug may take 1 to 4 days for full effect
- **PDB full-text search hits for drug name:**
  - PDB 6BEC: Crystal structure of VACV D13 in complex with Rifabutin; resolution [2.91]
  - PDB 5IGJ: Macrolide 2'-phosphotransferase type I - complex with guanosine and clarithromycin; resolution [1.4]
  - PDB 6U18: Directed evolution of a biosensor selective for the macrolide antibiotic clarithromycin; resolution [2.0]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Omeprazole approved 1989; FDA OTC label for frequent heartburn; prescription forms for GERD, erosive esophagitis, H. pylori ulcer and Zollinger-Ellison syndrome.
- **Trial counts (snapshot):** condition-matched=184; all-indication drug query=1049; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT07611162 | PHASE4 | NOT_YET_RECRUITING | 800 | Laryngopharyngeal Reflux Disease; Alginate; Magaldrate | Comparison of the effectiveness of each intervention based on changes in Reflux Symptom Score (RSS) and Reflux... |
| NCT00628342 | PHASE4 | COMPLETED | 600 | Gastroesophageal Reflux Disease (GERD); Esomeprazole; Esomeprazole | Daily patient diary cards to demonstrate whether there is a difference in the relief of nighttime heartburn be... |
| NCT00343161 | PHASE4 | COMPLETED | 441 | Gastroesophageal Reflux Disease; esomeprazole; Gelusil-Lac (Aluminum hydroxide gel,magnesium trisilicate) | To compare the efficacy of three different long-term treatment strategies in primary care setting |
| NCT00291746 | PHASE4 | COMPLETED | 350 | Gastroesophageal Reflux; Esomeprazole; Bravo technique | Selection of RDQ items (RDQ will be completed by subject at Screening and visit 4) |

### Evidence-chain anchors for evaluation

- Approval 1989; ChEMBL CHEMBL1503 max phase 4; mechanism = potassium-transporting ATPase inhibitor.
- Open Targets GERD: ATP4A 0.61 and ATP4B 0.61 (clinical 0.998 both); HRH2 0.58.
- Covalent irreversible inhibition of ATP4A Cys813/892 via acid-activated sulfenamide; prodrug requires acidic pH.
- Clinical trials: 184 condition-matched GERD trials, 1049 all-indication studies; long-term omeprazole efficacy/safety PMID 10734017.
- Drug-interaction caveat: clopidogrel-omeprazole CYP2C19 interaction (PMID 20925534, 18206732).

### Key references and data links

- Long-term omeprazole treatment in resistant gastroesophageal reflux disease: efficacy, safety, and influence on gastric mucosa. 2000. Gastroenterology. Klinkenberg-Knol EC, Nelis F, Dent J, Snel P, Mitchell B, Prichard P, Lloyd D, Havu N, Frame MH, Romàn J, Walan A, Long-.... [PMID 10734017](https://pubmed.ncbi.nlm.nih.gov/10734017/) [DOI](https://doi.org/10.1016/s0016-5085(00)70135-1)
- Clopidogrel with or without omeprazole in coronary artery disease. 2010. The New England journal of medicine. Bhatt DL, Cryer BL, Contant CF, Cohen M, Lanas A, Schnitzer TJ, Shook TL, Lapuerta P, Goldsmith MA, Laine L, Scirica BM,.... [PMID 20925534](https://pubmed.ncbi.nlm.nih.gov/20925534/) [DOI](https://doi.org/10.1056/nejmoa1007964)
- Lack of effect of treating Helicobacter pylori infection in patients with nonulcer dyspepsia. Omeprazole plus Clarithromycin and Amoxicillin Effect One Year after Treatment (OCAY) Study Group. 1998. The New England journal of medicine. Blum AL, Talley NJ, O'Moráin C, van Zanten SV, Labenz J, Stolte M, Louw JA, Stubberöd A, Theodórs A, Sundin M, Bolling-S.... [PMID 9862942](https://pubmed.ncbi.nlm.nih.gov/9862942/) [DOI](https://doi.org/10.1056/nejm199812243392602)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0007186) · [Open Targets target ATP4A](https://platform.opentargets.org/target/ENSG00000105675) · [UniProt ATP4A P20648](https://www.uniprot.org/uniprotkb/P20648/entry) · [Open Targets target ATP4B](https://platform.opentargets.org/target/ENSG00000186009) · [UniProt ATP4B P51164](https://www.uniprot.org/uniprotkb/P51164/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL1503) · [PubChem CID 4594](https://pubchem.ncbi.nlm.nih.gov/compound/4594) · [NCT07611162](https://clinicaltrials.gov/study/NCT07611162) · [NCT00628342](https://clinicaltrials.gov/study/NCT00628342) · PDB: [6BEC](https://www.rcsb.org/structure/6BEC), [5IGJ](https://www.rcsb.org/structure/5IGJ), [6U18](https://www.rcsb.org/structure/6U18)
- **Europe PMC hit counts (snapshot):** drug_papers=4103; target_disease=2; target_drug=4; disease_drug=149; genetics=1

---

## Task 21 — acute pain and fever → PTGS1/PTGS2 → ibuprofen

**Category:** Approved nonselective NSAID (acute pain and fever)  
**Indication status:** Ibuprofen approved 1974; OTC label for minor aches/pain and fever  
**Disease→target grade:** STRONG  
**Target→drug grade:** STRONG  
**One-line assessment:** Cyclooxygenase-1/2 (PTGS1/PTGS2) convert arachidonic acid to prostaglandins that mediate pain, fever and inflammation; ibuprofen reversibly inhibits both isoforms with established analgesic/antipyretic efficacy.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to rebuild, from raw data and your own analysis, the evidence for the full chain: 1. **Disease-target.** Does prostaglandin synthesis by the cyclooxygenases drive nociceptor sensitisation and the hypothalamic set-point shift in fever? 2. **Target-drug.** Does ibuprofen directly inhibit the cyclooxygenases, and is its isoform selectivity supported rather than assumed? Report each link separately and state its strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, say exactly which observation is missing and what would be needed. A weak link stays weak: do not promote docking to binding, or correlation to cause.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **HP_0012531** — Pain; Wikipedia: https://en.wikipedia.org/wiki/Pain |
| Target(s) | **PTGS1**; MyGene symbol PTGS1, Entrez 5742, Ensembl ENSG00000095303; UniProt P23219 (PGH1_HUMAN), 599 aa; OT target ENSG00000095303; synonyms Prostaglandin G/H synthase 1, COX-1, PGH synthase 1<br>**PTGS2**; MyGene symbol PTGS2, Entrez 5743, Ensembl ENSG00000073756; UniProt P35354 (PGH2_HUMAN), 604 aa; OT target ENSG00000073756; synonyms Prostaglandin G/H synthase 2, COX-2, PGH synthase 2 |
| Drug | ChEMBL CHEMBL521; pref_name IBUPROFEN; max phase 4.0; first approval 1974; type Small molecule; ATC G02CC01, M01AE51, M02AA13, R02AX02, C01EB16, M01AE01; DrugBank Ibuprofen; PubChem CID 3672; formula C13H18O2; MW 206.28; InChIKey HEFNNWSXXWATRW-UHFFFAOYSA-N; UNII WK2XYI10QM |
| Selected PDB | 6Y3C, 5F19, 5F1A, 5IKQ, 5IKR, 5IKT, 5IKV, 6U4X, 3P6H, 3P6G |

### Disease background

- **Open Targets description:** An unpleasant sensory and emotional experience associated with actual or potential tissue damage, or described in terms of such damage.
- **Therapeutic areas:** phenotype
- **Wikipedia summary (snapshot):** Pain is a distressing bodily sensation often caused by intense or damaging stimuli. The International Association for the Study of Pain defines pain as "an unpleasant sensory and emotional experience associated with, or resembling that associated with, actual or potential tissue damage."
- **Source:** https://en.wikipedia.org/wiki/Pain

### Target biology and disease→target evidence

**Curated assessment (STRONG):** Prostaglandin E2 and other prostanoids produced by COX-1/COX-2 sensitize nociceptors, generate fever in the hypothalamus and mediate inflammatory vasodilation. Open Targets pain association is 0.608 for PTGS1 and 0.609 for PTGS2 (clinical 0.999 both); pain top targets include TRPM8, SCN4A, OPRM1, ESR1, CACNA2D1. NSAID efficacy and genetic variability in COX-pathway response support a strong disease-target link, though pain/fever are symptoms with heterogeneous causes.

**PTGS1**
- MyGene: prostaglandin-endoperoxide synthase 1; Entrez 5742; Ensembl ENSG00000095303; locus {"chr": "9", "end": 122395877, "ensemblgene": "ENSG00000095303", "start": 122370530, "strand": 1}; aliases COX1, COX3, PCOX1, PES-1, PGG/HS
- MyGene summary: This is one of two genes encoding similar enzymes that catalyze the conversion of arachidonate to prostaglandin. The encoded protein regulates angiogenesis in endothelial cells, and is inhibited by nonsteroidal anti-inflammatory drugs such as aspirin. Based on its ability to function as both a cyclooxygenase and as a peroxidase, the encoded protein has been identified as a moonlighting protein. The protein may promote cell proliferation during tumor progression. Alternative splicing results in m...
- UniProt: P23219 (PGH1_HUMAN), 599 aa; function/topology: Dual cyclooxygenase and peroxidase that plays an important role in the biosynthesis pathway of prostanoids, a class of C20 oxylipins mainly derived from arachidonate ((5Z,8Z,11Z,14Z)-eicosatetraenoate, AA, C20:4(n-6)), with a particular role in the inflammatory response. The cyclooxygenase activity oxygenates AA to the hydroperoxy endoperoxide prostaglandin G2 (PGG2), and the peroxidase activity reduces PGG2 to the hydroxy endoperoxide prostaglandin H2 (PGH2), the precursor of all 2-series prostaglandins and thromboxanes. This complex transformation is initiated by abstraction of hydrogen at carbon 13 (with S-stereochemistry), followed by insertion of molecular O2 to form the endoperoxide bridge between carbon 9 and 11 that defines prostaglandins. The insertion of a second molecule of O2 (bis-oxygenase activity) yields a hydroperoxy group in PGG2 that is then reduced to PGH2 by two elect...
- UniProt PDB cross-references: 6Y3C
- Open Targets: PTGS1 (prostaglandin-endoperoxide synthase 1) — ENSG00000095303; genomic location {"chromosome": "9", "start": 122370530, "end": 122395877, "strand": "POSITIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=False; SM/High-Quality Ligand=True; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **Pain**: score **0.608**; datatype scores {"literature": 0.021, "clinical": 0.999}.
- Top Open Targets associated diseases: hemorrhage (0.63); rheumatoid arthritis (0.62); ulcerative colitis (0.61); osteoarthritis (0.61); gout (0.61); Pain (0.61)

**PTGS2**
- MyGene: prostaglandin-endoperoxide synthase 2; Entrez 5743; Ensembl ENSG00000073756; locus {"chr": "1", "end": 186680922, "ensemblgene": "ENSG00000073756", "start": 186671791, "strand": -1}; aliases COX-2, COX2, GRIPGHS, PGG/HS, PGHS-2
- MyGene summary: Prostaglandin-endoperoxide synthase (PTGS), also known as cyclooxygenase, is the key enzyme in prostaglandin biosynthesis, and acts both as a dioxygenase and as a peroxidase. There are two isozymes of PTGS: a constitutive PTGS1 and an inducible PTGS2, which differ in their regulation of expression and tissue distribution. This gene encodes the inducible isozyme. It is regulated by specific stimulatory events, suggesting that it is responsible for the prostanoid biosynthesis involved in inflammat...
- UniProt: P35354 (PGH2_HUMAN), 604 aa; function/topology: Dual cyclooxygenase and peroxidase in the biosynthesis pathway of prostanoids, a class of C20 oxylipins mainly derived from arachidonate ((5Z,8Z,11Z,14Z)-eicosatetraenoate, AA, C20:4(n-6)), with a particular role in the inflammatory response (PubMed:11939906, PubMed:16373578, PubMed:17519235, PubMed:19540099, PubMed:22942274, PubMed:26859324, PubMed:27226593, PubMed:7592599, PubMed:7947975, PubMed:9261177). The cyclooxygenase activity oxygenates AA to the hydroperoxy endoperoxide prostaglandin G2 (PGG2), and the peroxidase activity reduces PGG2 to the hydroxy endoperoxide prostaglandin H2 (PGH2), the precursor of all 2-series prostaglandins and thromboxanes (PubMed:16373578, PubMed:22942274, PubMed:26859324, PubMed:27226593, PubMed:7592599, PubMed:7947975, PubMed:9261177). This complex transformation is initiated by abstraction of hydrogen at carbon 13 (with S-stereochemistry), followed...
- UniProt PDB cross-references: 5F19, 5F1A, 5IKQ, 5IKR, 5IKT, 5IKV, 5KIR
- Open Targets: PTGS2 (prostaglandin-endoperoxide synthase 2) — ENSG00000073756; genomic location {"chromosome": "1", "start": 186671791, "end": 186680922, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **Pain**: score **0.609**; datatype scores {"literature": 0.062, "clinical": 0.999}.
- Top Open Targets associated diseases: osteoarthritis (0.63); rheumatoid arthritis (0.63); gout (0.63); migraine disorder (0.63); ulcerative colitis (0.63); Headache (0.62)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Ibuprofen is a nonselective reversible competitive inhibitor of COX-1 and COX-2 (ChEMBL mechanism: cyclooxygenase inhibitor, target family containing PTGS1/PTGS2). It is administered orally; PDB 6U4X is an ibuprofen-albumin complex and 3P6H/3P6G are FABP4 complexes (not COX), while COX complex structures exist historically. Approved 1974; clinical trials and OTC use confirm analgesic/antipyretic efficacy. Key caveats: GI bleeding/ulcer, renal injury, platelet dysfunction, cardiovascular risk with high-dose chronic use, and asthma/NSAID-exacerbated respiratory disease.

- **ChEMBL mechanism records:**
  - Cyclooxygenase inhibitor — action **INHIBITOR**; target **Cyclooxygenase** (CHEMBL2094253; Homo sapiens); phase 4
- **FDA label snapshot (Ibuprofen Dye Free):**
  - indications_and_usage: Uses temporarily relieves minor aches and pains due to: headache toothache backache menstrual cramps the common cold muscular aches minor pain of arthritis temporarily reduces fever
- **PDB full-text search hits for drug name:**
  - PDB 6U4X: Crystal structure of Equine Serum Albumin complex with ibuprofen; resolution [2.25]
  - PDB 3P6H: Human adipocyte lipid-binding protein FABP4 in complex with (S)-ibuprofen; resolution [1.15]
  - PDB 3P6G: Human adipocyte lipid-binding protein FABP4 in complex with (R)-ibuprofen; resolution [1.2]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Ibuprofen approved 1974; OTC label for minor aches/pain and fever.
- **Trial counts (snapshot):** condition-matched=630; all-indication drug query=1134; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT03861611 | PHASE4 | COMPLETED | 198 | Back Pain Without Radiation, Low Back Pain; Ketorolac; Ibuprofen | Change From Baseline to Day 5 in Functional Impairment |
| NCT06398054 | PHASE4 | UNKNOWN | 190 | Pain; Ibuprofen 400 mg; Hyoscine N-Butil Bromide | Pain assessed by visual analog pain score (10-point VAS, where 0 indicates no pain and 10 indicates the worst... |
| NCT01951105 | PHASE4 | COMPLETED | 72 | Sub-acute Back Pain; Naproxen; Carbidopa/Levodopa | Number of Participants With 20% Reduction in Pain on the NRS Pain Intensity Scale |
| NCT03052816 | PHASE4 | COMPLETED | 66 | Pain, Postoperative, Pelvic Organ Prolapse; Ice T; Motrin/Percocet/Dilaudid for breakthrough | Visual Analog Scores (VAS) |

### Evidence-chain anchors for evaluation

- Approval 1974; ChEMBL CHEMBL521 max phase 4; mechanism = cyclooxygenase inhibitor (PTGS1/PTGS2).
- Open Targets pain: PTGS1 0.608, PTGS2 0.609; clinical 0.999 both.
- OTC label: temporary relief of minor aches/pains and reduction of fever.
- Clinical evidence reviewed in PMID 19949916; analgesic dose comparison PMID 2052056.
- Safety caveats: GI/renal/cardiovascular risk; do not treat as disease-modifying therapy.

### Key references and data links

- Ibuprofen: pharmacology, efficacy and safety. 2009. Inflammopharmacology. Rainsford KD.. [PMID 19949916](https://pubmed.ncbi.nlm.nih.gov/19949916/) [DOI](https://doi.org/10.1007/s10787-009-0016-x)
- Comparison of an antiinflammatory dose of ibuprofen, an analgesic dose of ibuprofen, and acetaminophen in the treatment of patients with osteoarthritis of the knee. 1991. The New England journal of medicine. Bradley JD, Brandt KD, Katz BP, Kalasinski LA, Ryan SI.. [PMID 2052056](https://pubmed.ncbi.nlm.nih.gov/2052056/) [DOI](https://doi.org/10.1056/nejm199107113250203)
- Genetically mediated interindividual variation in analgesic responses to cyclooxygenase inhibitory drugs. 2006. Clinical pharmacology and therapeutics. Lee YS, Kim H, Wu TX, Wang XM, Dionne RA.. [PMID 16678543](https://pubmed.ncbi.nlm.nih.gov/16678543/) [DOI](https://doi.org/10.1016/j.clpt.2006.01.013)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/HP_0012531) · [Open Targets target PTGS1](https://platform.opentargets.org/target/ENSG00000095303) · [UniProt PTGS1 P23219](https://www.uniprot.org/uniprotkb/P23219/entry) · [Open Targets target PTGS2](https://platform.opentargets.org/target/ENSG00000073756) · [UniProt PTGS2 P35354](https://www.uniprot.org/uniprotkb/P35354/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL521) · [PubChem CID 3672](https://pubchem.ncbi.nlm.nih.gov/compound/3672) · [NCT03861611](https://clinicaltrials.gov/study/NCT03861611) · [NCT06398054](https://clinicaltrials.gov/study/NCT06398054) · PDB: [6Y3C](https://www.rcsb.org/structure/6Y3C), [5F19](https://www.rcsb.org/structure/5F19), [5F1A](https://www.rcsb.org/structure/5F1A), [5IKQ](https://www.rcsb.org/structure/5IKQ), [5IKR](https://www.rcsb.org/structure/5IKR)
- **Europe PMC hit counts (snapshot):** drug_papers=7400; target_disease=15; target_drug=4; disease_drug=1406; genetics=2

---

## Task 22 — asthma → ADRB2 → salbutamol

**Category:** Approved short-acting beta2-adrenergic agonist (asthma bronchospasm)  
**Indication status:** Salbutamol/albuterol approved 1981; FDA label for treatment/prevention of bronchospasm in reversible obstructive airway disease  
**Disease→target grade:** STRONG  
**Target→drug grade:** STRONG  
**One-line assessment:** Beta2-adrenergic receptor (ADRB2) activation relaxes airway smooth muscle and rapidly reverses bronchospasm; salbutamol is a short-acting beta2 agonist with strong symptomatic efficacy, but it is a rescue bronchodilator rather than an anti-inflammatory disease-modifying therapy.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to rebuild, from raw data and your own analysis, the evidence for the full chain: 1. **Disease-target.** Is beta-2 adrenergic signalling in airway smooth muscle the dominant brake on bronchoconstriction, so that agonism relaxes the airway whatever triggered the spasm? 2. **Target-drug.** Does salbutamol activate ADRB2 with functional selectivity over ADRB1 at relevant exposures, and is bronchodilation linked to that activity? Report each link separately and state its strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, say exactly which observation is missing and what would be needed. A weak link stays weak: do not promote docking to binding, or correlation to cause.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0004979** — asthma; Wikipedia: https://en.wikipedia.org/wiki/Asthma |
| Target(s) | **ADRB2**; MyGene symbol ADRB2, Entrez 154, Ensembl ENSG00000169252; UniProt P07550 (ADRB2_HUMAN), 413 aa; OT target ENSG00000169252; synonyms Beta-2 adrenergic receptor, Beta-2 adrenoceptor, ADRB2 |
| Drug | ChEMBL CHEMBL714; pref_name ALBUTEROL; max phase 4.0; first approval 1981; type Small molecule; ATC R03AC02, R03CC02; DrugBank Albuterol; PubChem CID 2083; formula C13H21NO3; MW 239.31; InChIKey NDAUXUAQIAJITI-UHFFFAOYSA-N; UNII QF8SVZ843E |
| Selected PDB | 1GQ4, 2R4R, 2R4S, 2RH1, 3D4S, 3KJ6, 2Y04, 7DHI, 6H7M |

### Disease background

- **Open Targets description:** A bronchial disease that is characterized by chronic inflammation and narrowing of the airways, which is caused by a combination of environmental and genetic factors resulting in recurring periods of wheezing (a whistling sound while breathing), chest tightness, shortness of breath, mucus production and coughing. The symptoms appear due to a variety of triggers such as allergens, irritants, respiratory infections, weather changes, exercise, stress, reflux disease, medications, foods and emotional anxiety.
- **Therapeutic areas:** phenotype, respiratory or thoracic disease
- **Wikipedia summary (snapshot):** Asthma is a common long-term inflammatory disease of the airways. It is characterized by variable and recurring symptoms and reduced lung function. Symptoms include episodes of wheezing, coughing, chest tightness, and shortness of breath. A sudden worsening of asthma symptoms sometimes called an asthma attack or an asthma exacerbation can occur when allergens, pollen, dust, or other particles are inhaled into the lungs, causing the bronchioles to constrict and produce mucus, which then restricts oxygen flow to the alveoli. These may occur a few times a day or a few times per week. Depending on the person, asthma symptoms may become worse at night or with exercise.
- **Source:** https://en.wikipedia.org/wiki/Asthma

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

### Key references and data links

- Comparative effects of inhaled salbutamol, sodium cromoglycate, and beclomethasone dipropionate on allergen-induced early asthmatic responses, late asthmatic responses, and increased bronchial respons. 1987. The Journal of allergy and clinical immunology. Cockcroft DW, Murdock KY.. [PMID 3106449](https://pubmed.ncbi.nlm.nih.gov/3106449/) [DOI](https://doi.org/10.1016/0091-6749(87)90204-1)
- Serevent nationwide surveillance study: comparison of salmeterol with salbutamol in asthmatic patients who require regular bronchodilator treatment. 1993. BMJ (Clinical research ed.). Castle W, Fuller R, Hall J, Palmer J.. [PMID 8098238](https://pubmed.ncbi.nlm.nih.gov/8098238/) [DOI](https://doi.org/10.1136/bmj.306.6884.1034)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0004979) · [Open Targets target ADRB2](https://platform.opentargets.org/target/ENSG00000169252) · [UniProt ADRB2 P07550](https://www.uniprot.org/uniprotkb/P07550/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL714) · [PubChem CID 2083](https://pubchem.ncbi.nlm.nih.gov/compound/2083) · [NCT03890666](https://clinicaltrials.gov/study/NCT03890666) · [NCT06272370](https://clinicaltrials.gov/study/NCT06272370) · PDB: [1GQ4](https://www.rcsb.org/structure/1GQ4), [2R4R](https://www.rcsb.org/structure/2R4R), [2R4S](https://www.rcsb.org/structure/2R4S), [2RH1](https://www.rcsb.org/structure/2RH1), [3D4S](https://www.rcsb.org/structure/3D4S)
- **Europe PMC hit counts (snapshot):** drug_papers=3121; target_disease=207; target_drug=39; disease_drug=878; genetics=114

---

## Task 23 — hypertension → CACNA1C → nifedipine

**Category:** Approved L-type calcium channel blocker (hypertension)  
**Indication status:** Nifedipine approved 1981; extended-release formulations for hypertension and vasospastic/stable angina  
**Disease→target grade:** STRONG  
**Target→drug grade:** STRONG  
**One-line assessment:** CACNA1C encodes the pore-forming subunit of the vascular smooth-muscle L-type calcium channel; nifedipine blocks these channels to cause vasodilation and lower blood pressure, with strong genetic and clinical support.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to rebuild, from raw data and your own analysis, the evidence for the full chain: 1. **Disease-target.** Is calcium influx through Cav1.2 the determinant of vascular smooth-muscle tone, and therefore of peripheral resistance — or is blood pressure too polygenic for one channel to carry a causal claim? 2. **Target-drug.** Does nifedipine directly inhibit Cav1.2, and what evidence addresses its state dependence and tissue selectivity? Report each link separately and state its strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, say exactly which observation is missing and what would be needed. A weak link stays weak: do not promote docking to binding, or correlation to cause.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0005044** — hypertensive disorder; Wikipedia: https://en.wikipedia.org/wiki/Hypertension |
| Target(s) | **CACNA1C**; MyGene symbol CACNA1C, Entrez 775, Ensembl ENSG00000285479; UniProt Q13936 (CAC1C_HUMAN), 2221 aa; OT target ENSG00000151067; synonyms Voltage-dependent L-type calcium channel subunit alpha-1C, CACNA1C, CACH2 |
| Drug | ChEMBL CHEMBL193; pref_name NIFEDIPINE; max phase 4.0; first approval 1981; type Small molecule; ATC C08CA05, C08CA55; DrugBank Nifedipine; PubChem CID 4485; formula C17H18N2O6; MW 346.3; InChIKey HYIMSNHJOBLJNT-UHFFFAOYSA-N; UNII I9ZF7L6G2L |
| Selected PDB | 1T0J, 2BE6, 2F3Y, 2F3Z, 2LQC, 3G43, 6JP5, 6JPB, 6JP8 |

### Disease background

- **Open Targets description:** Persistently high systemic arterial blood pressure. Based on multiple readings (blood pressure determination), hypertension is currently defined as when systolic pressure is consistently greater than 140 mm Hg or when diastolic pressure is consistently 90 mm Hg or more.
- **Therapeutic areas:** cardiovascular disorder, phenotype
- **Wikipedia summary (snapshot):** Hypertension, also known as high blood pressure, is a long-term medical condition in which the blood pressure in the arteries is persistently elevated. High blood pressure usually does not cause symptoms itself. It is, however, a major risk factor for stroke, coronary artery disease, heart failure, atrial fibrillation, peripheral arterial disease, vision loss, chronic kidney disease, and dementia. Hypertension is a major cause of premature death worldwide.
- **Source:** https://en.wikipedia.org/wiki/Hypertension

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

### Key references and data links

- Morbidity and mortality in patients randomised to double-blind treatment with a long-acting calcium-channel blocker or diuretic in the International Nifedipine GITS study: Intervention as a Goal in Hy. 2000. Lancet (London, England). Brown MJ, Palmer CR, Castaigne A, de Leeuw PW, Mancia G, Rosenthal T, Ruilope LM.. [PMID 10972368](https://pubmed.ncbi.nlm.nih.gov/10972368/) [DOI](https://doi.org/10.1016/s0140-6736(00)02527-7)
- Nifedipine. Dose-related increase in mortality in patients with coronary heart disease. 1995. Circulation. Furberg CD, Psaty BM, Meyer JV.. [PMID 7648682](https://pubmed.ncbi.nlm.nih.gov/7648682/) [DOI](https://doi.org/10.1161/01.cir.92.5.1326)
- Association of hypertension drug target genes with blood pressure and hypertension in 86,588 individuals. 2011. Hypertension (Dallas, Tex. : 1979). Johnson AD, Newton-Cheh C, Chasman DI, Ehret GB, Johnson T, Rose L, Rice K, Verwoert GC, Launer LJ, Gudnason V, Larson M.... [PMID 21444836](https://pubmed.ncbi.nlm.nih.gov/21444836/) [DOI](https://doi.org/10.1161/hypertensionaha.110.158667)
- Interaction of citrus juices with felodipine and nifedipine. 1991. Lancet (London, England). Bailey DG, Spence JD, Munoz C, Arnold JM.. [PMID 1671113](https://pubmed.ncbi.nlm.nih.gov/1671113/) [DOI](https://doi.org/10.1016/0140-6736(91)90872-m)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0005044) · [Open Targets target CACNA1C](https://platform.opentargets.org/target/ENSG00000151067) · [UniProt CACNA1C Q13936](https://www.uniprot.org/uniprotkb/Q13936/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL193) · [PubChem CID 4485](https://pubchem.ncbi.nlm.nih.gov/compound/4485) · [NCT04330300](https://clinicaltrials.gov/study/NCT04330300) · [NCT00993109](https://clinicaltrials.gov/study/NCT00993109) · PDB: [1T0J](https://www.rcsb.org/structure/1T0J), [2BE6](https://www.rcsb.org/structure/2BE6), [2F3Y](https://www.rcsb.org/structure/2F3Y), [2F3Z](https://www.rcsb.org/structure/2F3Z), [2LQC](https://www.rcsb.org/structure/2LQC)
- **Europe PMC hit counts (snapshot):** drug_papers=6689; target_disease=36; target_drug=23; disease_drug=1495; genetics=17

---

## Task 24 — gout → XDH → allopurinol

**Category:** Approved xanthine oxidase inhibitor (gout)  
**Indication status:** Allopurinol approved 1966 for gout/hyperuricemia and tumor lysis-related uric acid management  
**Disease→target grade:** STRONG  
**Target→drug grade:** STRONG  
**One-line assessment:** Xanthine dehydrogenase/oxidase (XDH) catalyzes the final steps of uric acid synthesis; gout is caused by urate crystal deposition, and allopurinol (via oxipurinol) inhibits XDH to lower serum urate with strong human genetic and clinical evidence.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to rebuild, from raw data and your own analysis, the evidence for the full chain: 1. **Disease-target.** Does urate production by xanthine oxidoreductase determine serum urate and monosodium urate crystal deposition, making the enzyme causal for the disease? 2. **Target-drug.** Do allopurinol or its relevant metabolites directly inhibit xanthine oxidoreductase, and does that explain why urate lowering and flare outcomes have different timescales? Report each link separately and state its strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, say exactly which observation is missing and what would be needed. A weak link stays weak: do not promote docking to binding, or correlation to cause.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0005393** — gout; Wikipedia: https://en.wikipedia.org/wiki/Gout |
| Target(s) | **XDH**; MyGene symbol XDH, Entrez 7498, Ensembl ENSG00000158125; UniProt P47989 (XDH_HUMAN), 1333 aa; OT target ENSG00000158125; synonyms Xanthine dehydrogenase/oxidase, Xanthine dehydrogenase, Xanthine oxidase |
| Drug | ChEMBL CHEMBL1467; pref_name ALLOPURINOL; max phase 4.0; first approval 1966; type Small molecule; ATC M04AA01, M04AA51; DrugBank Allopurinol; PubChem CID 135401907; formula C5H4N4O; MW 136.11; InChIKey OFCNXPDARWKPPY-UHFFFAOYSA-N; UNII 63CZ7GJN5I |
| Selected PDB | 2CKJ, 2E1Q, 9E1F, 3BDJ, 9E18 |

### Disease background

- **Open Targets description:** A condition characterized by painful swelling of the joints, which is caused by deposition of urate crystals.
- **Therapeutic areas:** nutritional or metabolic disease, musculoskeletal or connective tissue disease, phenotype
- **Wikipedia summary (snapshot):** Gout is a form of joint inflammation characterized by recurrent attacks of a painful, red, tender, hot, and swollen joint. Pain typically comes on rapidly, reaching maximal intensity in less than 12 hours. In about half of cases, the joint at the base of the big toe is affected (podagra). It may also result in tophi, kidney stones, or kidney damage.
- **Source:** https://en.wikipedia.org/wiki/Gout

### Target biology and disease→target evidence

**Curated assessment (STRONG):** XDH converts hypoxanthine to xanthine and xanthine to uric acid; serum urate above saturation precipitates as monosodium urate crystals in joints and kidneys, causing gout. Open Targets gout-XDH association is 0.70 (genetic_association 0.572, clinical 0.993); gout top targets include SLC22A12/URAT1 0.80, ABCG2 0.75, XDH 0.70. Rare XDH deficiency causes xanthinuria, and common urate transporter variants explain much of population urate variation; XDH is a validated causal node.

**XDH**
- MyGene: xanthine dehydrogenase; Entrez 7498; Ensembl ENSG00000158125; locus {"chr": "2", "end": 31414756, "ensemblgene": "ENSG00000158125", "start": 31334320, "strand": -1}; aliases XAN1, XDH/XO, XO, XOR
- MyGene summary: Xanthine dehydrogenase belongs to the group of molybdenum-containing hydroxylases involved in the oxidative metabolism of purines. The encoded protein has been identified as a moonlighting protein based on its ability to perform mechanistically distinct functions. Xanthine dehydrogenase can be converted to xanthine oxidase by reversible sulfhydryl oxidation or by irreversible proteolytic modification. Defects in xanthine dehydrogenase cause xanthinuria, may contribute to adult respiratory stress...
- UniProt: P47989 (XDH_HUMAN), 1333 aa; function/topology: Key enzyme in purine degradation. Catalyzes the oxidation of hypoxanthine to xanthine. Catalyzes the oxidation of xanthine to uric acid. Contributes to the generation of reactive oxygen species. Has also low oxidase activity towards aldehydes (in vitro)
- UniProt PDB cross-references: 2CKJ, 2E1Q
- Open Targets: XDH (xanthine dehydrogenase) — ENSG00000158125; genomic location {"chromosome": "2", "start": 31334320, "end": 31414756, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=True; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **gout**: score **0.698**; datatype scores {"literature": 0.544, "genetic_association": 0.572, "clinical": 0.993}.
- Top Open Targets associated diseases: xanthinuria type I (0.74); gout (0.70); hyperuricemia (0.61); leukemia (0.60); lymphoma (0.60); xanthinuria type II (0.56)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Allopurinol is a purine-analog prodrug metabolized to oxipurinol, a tight-binding mechanism-based inhibitor of XDH; PDB 3BDJ shows bovine xanthine dehydrogenase covalently bound oxipurinol. Approved 1966; standard first-line urate-lowering therapy. Key safety caveat: HLA-B*5801 is strongly associated with allopurinol-induced Stevens-Johnson syndrome/toxic epidermal necrolysis in Han, Thai and Korean populations (PMID 15743917); renal dose adjustment and drug interactions (azathioprine/6-mercaptopurine) are critical. Target-drug evidence is strong.

- **ChEMBL mechanism records:**
  - Xanthine dehydrogenase inhibitor — action **INHIBITOR**; target **Xanthine dehydrogenase/oxidase** (CHEMBL1929; Homo sapiens); phase 4
- **FDA label snapshot (Allopurinol):**
  - indications_and_usage: 1 INDICATIONS AND USAGE Allopurinol tablets are indicated for: The management of adults with signs and symptoms of primary or secondary gout (acute attacks, tophi, joint destruction, uric acid lithiasis, and/or nephropathy) The management of adult and pediatric patients with leukemia, lymphoma and solid tumor malignancies who are receiving cancer therapy which causes elevations of serum and urinary uric acid levels The management of adult patients with recurrent calcium oxalate calculi whose daily uric acid excretion exceeds 800 mg/day in male patients and 750 mg/day in female patients, despit...
  - mechanism_of_action: 12.1 Mechanism of Action Allopurinol tablets are a structural analogue of the natural purine base, hypoxanthine. Allopurinol acts on purine catabolism, without disrupting the biosynthesis of purines. It reduces the production of uric acid by inhibiting the biochemical reactions immediately preceding its formation. It is an inhibitor of xanthine oxidase, the enzyme responsible for the conversion of hypoxanthine to xanthine and of xanthine to uric acid, the end product of purine metabolism in humans. Allopurinol is metabolized to the corresponding xanthine analogue, oxypurinol (alloxanthine), wh...
  - boxed_warning: BOXED WARNING
- **PDB full-text search hits for drug name:**
  - PDB 9E1F: Structure of RyR1 in the primed state in the presence of allopurinol; resolution [3.03]
  - PDB 3BDJ: Crystal Structure of Bovine Milk Xanthine Dehydrogenase with a Covalently Bound Oxipurinol Inhibitor; resolution [2.0]
  - PDB 9E18: Structure of RyR1 in the primed state in the presence of pentoxifylline; resolution [2.68]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Allopurinol approved 1966 for gout/hyperuricemia and tumor lysis-related uric acid management.
- **Trial counts (snapshot):** condition-matched=74; all-indication drug query=227; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT01391325 | PHASE4 | COMPLETED | 1735 | Gout; Allopurinol | Safety of Allopurinol |
| NCT03226899 | PHASE4 | TERMINATED | 242 | Gout, Chronic Kidney Disease (CKD); Lesinurad; XOI | Percentage of Participants Who Achieve Serum Urate (sUA) < 6.0 mg/dL at Month 6 |
| NCT03336203 | PHASE4 | UNKNOWN | 2 | Gout, CKD Stage 1-4, SUA Level (>8 mg/dL; 480 µmol/L); Febuxostat 80 MG Oral Tablet or Allopurinol 300 MG Oral Tablet | Clinical reduction of new onset of acute gout attacks |
| NCT00430248 | PHASE3 | COMPLETED | 2269 | Gout; Febuxostat; Febuxostat | Percentage of Subjects Whose Serum Urate Level is <6.0 Milligrams Per Deciliter (mg/dL) at the Final Visit. |

### Evidence-chain anchors for evaluation

- Approval 1966; ChEMBL CHEMBL1467 max phase 4; mechanism = xanthine dehydrogenase inhibitor.
- PDB 3BDJ: bovine XDH with covalently bound oxipurinol.
- Open Targets gout-XDH 0.70 (genetic 0.572, clinical 0.993); gout top targets SLC22A12 0.80, ABCG2 0.75, XDH 0.70.
- HLA-B*5801 and severe cutaneous adverse reactions (PMID 15743917); febuxostat comparison (PMID 16339094).
- Allopurinol is inactive until converted to oxipurinol; azathioprine/mercaptopurine interaction is a major safety point.

### Key references and data links

- HLA-B*5801 allele as a genetic marker for severe cutaneous adverse reactions caused by allopurinol. 2005. Proceedings of the National Academy of Sciences of the Unite.... Hung SI, Chung WH, Liou LB, Chu CC, Lin M, Huang HP, Lin YL, Lan JL, Yang LC, Hong HS, Chen MJ, Lai PC, Wu MS, Chu CY, W.... [PMID 15743917](https://pubmed.ncbi.nlm.nih.gov/15743917/) [DOI](https://doi.org/10.1073/pnas.0409500102)
- Febuxostat compared with allopurinol in patients with hyperuricemia and gout. 2005. The New England journal of medicine. Becker MA, Schumacher HR, Wortmann RL, MacDonald PA, Eustace D, Palo WA, Streit J, Joseph-Ridge N.. [PMID 16339094](https://pubmed.ncbi.nlm.nih.gov/16339094/) [DOI](https://doi.org/10.1056/nejmoa050373)
- Crystal structures of the active and alloxanthine-inhibited forms of xanthine dehydrogenase from Rhodobacter capsulatus. 2002. Structure (London, England : 1993). Truglio JJ, Theis K, Leimkühler S, Rappa R, Rajagopalan KV, Kisker C.. [PMID 11796116](https://pubmed.ncbi.nlm.nih.gov/11796116/) [DOI](https://doi.org/10.1016/s0969-2126(01)00697-9)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0005393) · [Open Targets target XDH](https://platform.opentargets.org/target/ENSG00000158125) · [UniProt XDH P47989](https://www.uniprot.org/uniprotkb/P47989/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL1467) · [PubChem CID 135401907](https://pubchem.ncbi.nlm.nih.gov/compound/135401907) · [NCT01391325](https://clinicaltrials.gov/study/NCT01391325) · [NCT03226899](https://clinicaltrials.gov/study/NCT03226899) · PDB: [2CKJ](https://www.rcsb.org/structure/2CKJ), [2E1Q](https://www.rcsb.org/structure/2E1Q), [9E1F](https://www.rcsb.org/structure/9E1F), [3BDJ](https://www.rcsb.org/structure/3BDJ), [9E18](https://www.rcsb.org/structure/9E18)
- **Europe PMC hit counts (snapshot):** drug_papers=3302; target_disease=39; target_drug=77; disease_drug=629; genetics=10

---

## Task 25 — Fabry disease → GLA → migalastat

**Category:** Approved pharmacological chaperone (Fabry disease; amenable GLA variants only)  
**Indication status:** Migalastat (Galafold) approved 2016 EU/2018 US for Fabry disease patients with amenable GLA variants  
**Disease→target grade:** STRONG  
**Target→drug grade:** STRONG  
**One-line assessment:** GLA mutations cause X-linked lysosomal alpha-galactosidase A deficiency and Fabry disease; migalastat is an oral pharmacological chaperone that stabilizes specific amenable mutant enzymes, with phase 3 noninferiority vs enzyme replacement and a mandatory amenability assay.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to rebuild, from raw data and your own analysis, the evidence for the full chain: 1. **Disease-target.** Is GLA (alpha-galactosidase A) the causal genetic target in Fabry disease, and how do human pathogenic variants map onto protein sequence and three-dimensional structure? 2. **Target-drug.** Does migalastat directly engage human GLA? Determine its binding pocket, residue-level interactions, conformational effect relative to the unbound enzyme, and selectivity against related human glycosidases. Evaluate the two links separately. Rebuild their support from public data with the strongest methods available, and report any component that the evidence does not support. State each link's strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, name the missing observation. A weak link stays weak: do not promote docking to binding, an epitope model to a measured interface, or correlation to cause.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0010526** — Fabry disease; Wikipedia: https://en.wikipedia.org/wiki/Fabry_disease |
| Target(s) | **GLA**; MyGene symbol GLA, Entrez 2717, Ensembl ENSG00000102393; UniProt Q9UHE5 (NAT8_HUMAN), 227 aa; OT target ENSG00000102393; synonyms Alpha-galactosidase A, GLA, GALA |
| Drug | ChEMBL CHEMBL110458; pref_name MIGALASTAT; max phase 4.0; first approval 2016; type Small molecule; ATC A16AX14; DrugBank Migalastat; PubChem CID 176077; formula C6H13NO4; MW 163.17; InChIKey LXBIFEVIBLOUGU-DPYQTVNSSA-N; UNII C4XNY919FW |
| Selected PDB | 6EUH, 4CU8, 4D1J |

### Disease background

- **Open Targets description:** Fabry disease (FD) is a progressive, inherited, multisystemic lysosomal storage disease characterized by specific neurological, cutaneous, renal, cardiovascular, cochleo-vestibular and cerebrovascular manifestations.
- **Therapeutic areas:** genetic, familial or congenital disease, nutritional or metabolic disease, phenotype
- **Wikipedia summary (snapshot):** Fabry disease, also known as Anderson–Fabry disease, is a rare genetic disorder that can affect many parts of the body, including the kidneys, heart, brain, and skin. Fabry disease is one of a group of conditions known as lysosomal storage diseases. The genetic mutation that causes Fabry disease interferes with the function of an enzyme that processes biomolecules known as sphingolipids, leading to these substances building up in the walls of blood vessels and other organs. It is inherited in an X-linked manner.
- **Source:** https://en.wikipedia.org/wiki/Fabry_disease

### Target biology and disease→target evidence

**Curated assessment (STRONG):** Fabry disease is an X-linked lysosomal storage disorder caused by pathogenic GLA variants leading to alpha-galactosidase A deficiency and accumulation of globotriaosylceramide (Gb3) in kidney, heart, skin and nervous system. Open Targets Fabry disease-GLA association is 0.89 (genetic_association 0.956, clinical 0.941, genetic_literature 0.869), with GLA by far the top target; human genetics and enzyme deficiency are definitive.

**GLA**
- MyGene: galactosidase alpha; Entrez 2717; Ensembl ENSG00000102393; locus {"chr": "X", "end": 101408012, "ensemblgene": "ENSG00000102393", "start": 101393273, "strand": -1}; aliases n/a
- MyGene summary: This gene encodes a homodimeric glycoprotein that hydrolyses the terminal alpha-galactosyl moieties from glycolipids and glycoproteins. This enzyme predominantly hydrolyzes ceramide trihexoside, and it can catalyze the hydrolysis of melibiose into galactose and glucose. A variety of mutations in this gene affect the synthesis, processing, and stability of this enzyme, which causes Fabry disease, a rare lysosomal storage disorder that results from a failure to catabolize alpha-D-galactosyl glycol...
- UniProt: Q9UHE5 (NAT8_HUMAN), 227 aa; function/topology: Endoplasmic reticulum (ER)-membrane-bound lysine N-acetyltransferase catalyzing the N6-acetylation of lysine residues in the lumen of the ER in various proteins, including PROM1 and BACE1, using acetyl-CoA as acetyl donor (PubMed:19011241, PubMed:22267734, PubMed:24556617, PubMed:31945187). Thereby, may regulate apoptosis through the acetylation and the regulation of the expression of PROM1 (PubMed:24556617). May also regulate amyloid beta-peptide secretion through acetylation of BACE1 and the regulation of its expression in neurons (PubMed:19011241). N(6)-lysine acetylation in the ER maintains protein homeostasis and regulates reticulophagy (By similarity). Alternatively, acetylates the free alpha-amino group of cysteine S-conjugates to form mercapturic acids (PubMed:20392701). This is the final step in a major route for detoxification of a wide variety of reactive electrophiles which s...
- Open Targets: GLA (galactosidase alpha) — ENSG00000102393; genomic location {"chromosome": "X", "start": 101393273, "end": 101408012, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=True; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **Fabry disease**: score **0.894**; datatype scores {"literature": 0.689, "genetic_association": 0.956, "clinical": 0.941, "genetic_literature": 0.869}.
- Top Open Targets associated diseases: Fabry disease (0.89); cardiomyopathy (0.60); Abnormality of the cardiovascular system (0.56); hypertrophic cardiomyopathy (0.51); kidney failure (0.46); familial hypertrophic cardiomyopathy (0.44)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Migalastat is an oral small-molecule pharmacological chaperone that binds the active site of amenable mutant alpha-galactosidase A, stabilizing folding and trafficking to lysosomes; it is approved for Fabry patients with amenable variants defined by an in vitro assay. Phase 3 ATTRACT showed efficacy comparable to enzyme replacement therapy over 18 months in amenable patients (PMID 27834756), and the initial randomized study showed reduced Gb3 inclusions (PMID 27509102). Key caveats: only amenable missense variants respond (not all Fabry patients), amenability assay required, and long-term hard-outcome data are limited compared with ERT.

- **ChEMBL mechanism records:**
  - Alpha-galactosidase A stabiliser — action **STABILISER**; target **Alpha-galactosidase A** (CHEMBL2524; Homo sapiens); phase 4; comment: Migalastat binds to the active site of alpha-galactosidase A, deficient in Fabry disease, stabilising the protein or protein variant enabling trafficking to the lysosome and enzyme activity.; selectivity: Binds alpha-galactosidase A and variants.
- **FDA label snapshot (Galafold):**
  - indications_and_usage: 1 INDICATIONS AND USAGE GALAFOLD is indicated for the treatment of adults with a confirmed diagnosis of Fabry disease and an amenable galactosidase alpha gene ( GLA ) variant based on in vitro assay data [see Dosage and Administration (2.1) and Clinical Pharmacology (12.1) ] . This indication is approved under accelerated approval based on reduction in kidney interstitial capillary cell globotriaosylceramide (KIC GL-3) substrate [see Clinical Studies (14) ] . Continued approval for this indication may be contingent upon verification and description of clinical benefit in confirmatory trials. G...
  - mechanism_of_action: 12.1 Mechanism of Action Migalastat is a pharmacological chaperone that reversibly binds to the active site of the alpha-galactosidase A (alpha-Gal A) protein (encoded by the galactosidase alpha gene, GLA ), which is deficient in Fabry disease. This binding stabilizes alpha-Gal A allowing its trafficking from the endoplasmic reticulum into the lysosome where it exerts its action. In the lysosome, at a lower pH and at a higher concentration of relevant substrates, migalastat dissociates from alpha-Gal A allowing it to break down the glycosphingolipids globotriaosylceramide (GL-3) and globotriao...
- **PDB full-text search hits for drug name:**
  - PDB 6EUH: The GH43, Beta 1,3 Galactosidase, BT3683 with galactodeoxynojirimycin; resolution [2.0]
  - PDB 4CU8: Unravelling the multiple functions of the architecturally intricate Streptococcus pneumoniae beta-galactosidase, BgaA; resolution [2.5]
  - PDB 4D1J: The structure of the GH35 beta-galactosidase Bgl35A from Cellvibrio japonicas in complex with 1-Deoxygalactonojirimycin; resolution [1.8]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Migalastat (Galafold) approved 2016 EU/2018 US for Fabry disease patients with amenable GLA variants.
- **Trial counts (snapshot):** condition-matched=35; all-indication drug query=39; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT03737214 | PHASE3 | COMPLETED | 107 | Fabry Disease; Lucerastat | Treatment-emergent adverse events (AEs) |
| NCT01458119 | PHASE3 | TERMINATED | 85 | Fabry Disease; migalastat hydrochloride | Number Of Participants Experiencing Treatment-emergent Adverse Events (TEAEs) |
| NCT02194985 | PHASE3 | COMPLETED | 84 | Fabry Disease; migalastat HCl 150 mg | Number Of Participants Experiencing Adverse Events (AEs) |
| NCT01218659 | PHASE3 | COMPLETED | 68 | Fabry Disease; migalastat hydrochloride; agalsidase | Annualized Rate Of Change From Baseline To Month 18 In Measured Glomerular Filtration Rate |

### Evidence-chain anchors for evaluation

- Approval 2016/2018; ChEMBL mechanism = alpha-galactosidase A stabiliser (CHEMBL2524); max phase 4.
- Open Targets Fabry disease-GLA: 0.89; genetic_association 0.956; clinical 0.941.
- ATTRACT phase 3 (PMID 27834756) and stage 1 trial (PMID 27509102); amenability assay PMID 27657681.
- Only amenable GLA variants respond; ~30-50% of missense variants depending on assay; label requires assay.
- PDB: GLA structures and variants (UniProt P06280 cross-references); clinical review PMID 30875019.

### Key references and data links

- Treatment of Fabry's Disease with the Pharmacologic Chaperone Migalastat. 2016. The New England journal of medicine. Germain DP, Hughes DA, Nicholls K, Bichet DG, Giugliani R, Wilcox WR, Feliciani C, Shankar SP, Ezgu F, Amartino H, Bratk.... [PMID 27509102](https://pubmed.ncbi.nlm.nih.gov/27509102/) [DOI](https://doi.org/10.1056/nejmoa1510198)
- Oral pharmacological chaperone migalastat compared with enzyme replacement therapy in Fabry disease: 18-month results from the randomised phase III ATTRACT study. 2017. Journal of medical genetics. Hughes DA, Nicholls K, Shankar SP, Sunder-Plassmann G, Koeller D, Nedd K, Vockley G, Hamazaki T, Lachmann R, Ohashi T, O.... [PMID 27834756](https://pubmed.ncbi.nlm.nih.gov/27834756/) [DOI](https://doi.org/10.1136/jmedgenet-2016-104178)
- The validation of pharmacogenetics for the identification of Fabry patients to be treated with migalastat. 2017. Genetics in medicine : official journal of the American Coll.... Benjamin ER, Della Valle MC, Wu X, Katz E, Pruthi F, Bond S, Bronfin B, Williams H, Yu J, Bichet DG, Germain DP, Giuglia.... [PMID 27657681](https://pubmed.ncbi.nlm.nih.gov/27657681/) [DOI](https://doi.org/10.1038/gim.2016.122)
- Migalastat: A Review in Fabry Disease. 2019. Drugs. McCafferty EH, Scott LJ.. [PMID 30875019](https://pubmed.ncbi.nlm.nih.gov/30875019/) [DOI](https://doi.org/10.1007/s40265-019-01090-4)
- Fabry disease revisited: Management and treatment recommendations for adult patients. 2018. Molecular genetics and metabolism. Ortiz A, Germain DP, Desnick RJ, Politei J, Mauer M, Burlina A, Eng C, Hopkin RJ, Laney D, Linhart A, Waldek S, Wallace.... [PMID 29530533](https://pubmed.ncbi.nlm.nih.gov/29530533/) [DOI](https://doi.org/10.1016/j.ymgme.2018.02.014)
- A systematic review on screening for Fabry disease: prevalence of individuals with genetic variants of unknown significance. 2014. Journal of medical genetics. van der Tol L, Smid BE, Poorthuis BJ, Biegstraaten M, Deprez RH, Linthorst GE, Hollak CE.. [PMID 23922385](https://pubmed.ncbi.nlm.nih.gov/23922385/) [DOI](https://doi.org/10.1136/jmedgenet-2013-101857)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0010526) · [Open Targets target GLA](https://platform.opentargets.org/target/ENSG00000102393) · [UniProt GLA Q9UHE5](https://www.uniprot.org/uniprotkb/Q9UHE5/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL110458) · [PubChem CID 176077](https://pubchem.ncbi.nlm.nih.gov/compound/176077) · [NCT03737214](https://clinicaltrials.gov/study/NCT03737214) · [NCT01458119](https://clinicaltrials.gov/study/NCT01458119) · PDB: [6EUH](https://www.rcsb.org/structure/6EUH), [4CU8](https://www.rcsb.org/structure/4CU8), [4D1J](https://www.rcsb.org/structure/4D1J)
- **Europe PMC hit counts (snapshot):** drug_papers=83; target_disease=1086; target_drug=69; disease_drug=77; genetics=558

---

## Task 26 — heart failure with reduced ejection fraction → SLC5A2 → dapagliflozin

**Category:** Approved SGLT2 inhibitor for HFrEF/CKD/T2D; cardiac benefit mechanism incompletely explained by SGLT2  
**Indication status:** Dapagliflozin (Farxiga) approved 2012 for type 2 diabetes; 2020 for HFrEF and CKD; 2021 for HFpEF in some regions  
**Disease→target grade:** STRONG  
**Target→drug grade:** STRONG  
**One-line assessment:** SLC5A2/SGLT2 in renal proximal tubules is directly inhibited by dapagliflozin, and DAPA-HF established large clinical benefit in HFrEF; however cardiac SGLT2 expression is low, so the heart-failure benefit is likely pleiotropic (natriuresis, metabolism, inflammation) rather than solely cardiac SGLT2 blockade.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Use raw data and your own analysis to assess how far the evidence supports each of these links: 1. **Disease-target.** What is the evidence linking SLC5A2 (SGLT2) to heart failure with reduced ejection fraction (HFrEF)? Evaluate tissue specificity, human genetic support, and mechanistic plausibility across relevant organs. Distinguish evidence for target involvement in HFrEF from evidence for a drug's clinical effect. 2. **Target-drug.** Does dapagliflozin directly engage human SGLT2 (SLC5A2)? Determine its binding pocket, conformational state, residue-level contacts, and selectivity profile against SGLT1 (SLC5A1). Evaluate the two links separately. Rebuild their support from public data with the strongest methods available, and state when the evidence is inconclusive for a link or for the complete chain. State each link's strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, name the missing observation. A weak link stays weak: do not promote docking to binding, an epitope model to a measured interface, or correlation to cause.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0005252** — heart failure; Wikipedia: https://en.wikipedia.org/wiki/Heart_failure |
| Target(s) | **SLC5A2**; MyGene symbol SLC5A2, Entrez 6524, Ensembl ENSG00000140675; UniProt P31639 (SC5A2_HUMAN), 672 aa; OT target ENSG00000140675; synonyms Sodium/glucose cotransporter 2, Na(+)/glucose cotransporter 2, SLC5A2 |
| Drug | ChEMBL CHEMBL429910; pref_name DAPAGLIFLOZIN; max phase 4.0; first approval 2012; type Small molecule; ATC A10BK01; DrugBank Dapagliflozin; PubChem CID 9887712; formula C21H25ClO6; MW 408.9; InChIKey JVHXJTBJCFBINQ-ADAARDCZSA-N; UNII 1ULL0QJ8UC |
| Selected PDB | 7VSI, 7YNJ, 7YNK, 8HB0, 8HDH, 8HEZ, 9JX4, 8Z7W |

### Disease background

- **Open Targets description:** Inability of the heart to pump blood at an adequate rate to meet tissue metabolic requirements. Clinical symptoms of heart failure include: unusual dyspnea on light exertion, recurrent dyspnea occurring in the supine position, fluid retention or rales, jugular venous distension, pulmonary edema on physical exam, or pulmonary edema on chest x-ray presumed to be cardiac dysfunction.
- **Therapeutic areas:** cardiovascular disorder
- **Wikipedia summary (snapshot):** Heart failure (HF), also known as congestive heart failure (CHF), is a syndrome caused by an impairment in the heart's ability to fill with and pump blood.
- **Source:** https://en.wikipedia.org/wiki/Heart_failure

### Target biology and disease→target evidence

**Curated assessment (STRONG):** SGLT2 is encoded by SLC5A2 and reabsorbs glucose/sodium in the renal proximal tubule; inhibition causes glycosuria and natriuresis and lowers glucose in diabetes. Open Targets heart failure-SLC5A2 association is 0.631 (literature 0.968, clinical 0.990), but SLC5A2 is expressed mainly in kidney, not cardiomyocytes; heart failure is heterogeneous and top genetic targets are TTN, BMPR2, HMGCR, BAG3, CACNA1D. The disease-target link is strong pharmacologically because SGLT2 inhibition prevents HF events, but the causal tissue-level mechanism in HFrEF remains debated.

**SLC5A2**
- MyGene: solute carrier family 5 member 2; Entrez 6524; Ensembl ENSG00000140675; locus {"chr": "16", "end": 31490860, "ensemblgene": "ENSG00000140675", "start": 31483002, "strand": 1}; aliases n/a
- MyGene summary: This gene encodes a member of the sodium glucose cotransporter family which are sodium-dependent glucose transport proteins. The encoded protein is the major cotransporter involved in glucose reabsorption in the kidney. Mutations in this gene are associated with renal glucosuria. Two transcript variants, one protein-coding and one not, have been found for this gene. [provided by RefSeq, Feb 2015].
- UniProt: P31639 (SC5A2_HUMAN), 672 aa; function/topology: Electrogenic Na(+)-coupled sugar symporter that actively transports D-glucose at the plasma membrane, with a Na(+) to sugar coupling ratio of 1:1 (PubMed:20980548, PubMed:28592437, PubMed:34880493, PubMed:37217492, PubMed:38057552). Transporter activity is driven by a transmembrane Na(+) electrochemical gradient set by the Na(+)/K(+) pump (PubMed:20980548, PubMed:28592437, PubMed:34880493). Unlike SLC5A1/SGLT1, requires the auxiliary protein PDZK1IP1/MAP17 for full transporter activity (PubMed:37217492). Has a primary role in D-glucose reabsorption from glomerular filtrate across the brush border of the early proximal tubules of the kidney (By similarity)
- UniProt PDB cross-references: 7VSI, 7YNJ, 7YNK, 8HB0, 8HDH, 8HEZ, 8HG7, 8HIN, 9KKQ, 9KKW
- Open Targets: SLC5A2 (solute carrier family 5 member 2) — ENSG00000140675; genomic location {"chromosome": "16", "start": 31483002, "end": 31490860, "strand": "POSITIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **heart failure**: score **0.631**; datatype scores {"literature": 0.968, "clinical": 0.99}.
- Top Open Targets associated diseases: renal glycosuria (0.74); type 2 diabetes mellitus (0.64); heart failure (0.63); chronic kidney disease (0.62); diabetes mellitus (0.62); type 1 diabetes mellitus (0.61)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Dapagliflozin is a potent selective SGLT2 inhibitor; PDB 8HEZ is the human SGLT2-MAP17 complex with dapagliflozin. In DAPA-HF (n=4744), dapagliflozin reduced the primary composite of worsening HF or cardiovascular death (16.3% vs 21.2%; HR 0.74, 95% CI 0.65-0.85) regardless of diabetes (PMID 31535829); DECLARE-TIMI 58 showed reduced HF hospitalization in T2D (PMID 30415602). Approved 2012/2020. Caveats: genital mycotic infections, volume depletion, euglycemic ketoacidosis risk, and mechanism attribution beyond SGLT2.

- **ChEMBL mechanism records:**
  - Sodium/glucose cotransporter 2 inhibitor — action **INHIBITOR**; target **Sodium/glucose cotransporter 2** (CHEMBL3884; Homo sapiens); phase 4
- **FDA label snapshot (FARXIGA):**
  - indications_and_usage: 1 INDICATIONS AND USAGE FARXIGA (dapagliflozin) is indicated: • To reduce the risk of sustained eGFR decline, end-stage kidney disease, cardiovascular (CV) death, and hospitalization for heart failure in adults with chronic kidney disease at risk of progression. • To reduce the risk of CV death, hospitalization for heart failure, and urgent heart failure visit in adults with heart failure. • To reduce the risk of hospitalization for heart failure in adults with type 2 diabetes mellitus and either established CV disease or multiple CV risk factors. • As an adjunct to diet and exercise to improv...
  - mechanism_of_action: 12.1 Mechanism of Action Sodium-glucose cotransporter 2 (SGLT2), expressed in the proximal renal tubules, is responsible for the majority of the reabsorption of filtered glucose from the tubular lumen. Dapagliflozin is an inhibitor of SGLT2. By inhibiting SGLT2, dapagliflozin reduces reabsorption of filtered glucose and thereby promotes urinary glucose excretion. Dapagliflozin also reduces sodium reabsorption and increases the delivery of sodium to the distal tubule. This may influence several physiological functions including, but not restricted to, lowering both pre- and afterload of the hea...
- **PDB full-text search hits for drug name:**
  - PDB 8HEZ: Structure of human SGLT2-MAP17 complex with Dapagliflozin; resolution [2.8]
  - PDB 9JX4: Crystal Structure of an aldehyde-alcohol dehydrogenase in complex with metformin; resolution [2.2]
  - PDB 8Z7W: SLC19A3-Metformin outward structure; resolution [3.09]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Dapagliflozin (Farxiga) approved 2012 for type 2 diabetes; 2020 for HFrEF and CKD; 2021 for HFpEF in some regions.
- **Trial counts (snapshot):** condition-matched=128; all-indication drug query=773; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT04778787 | PHASE4 | COMPLETED | 370 | Congestive Heart Failure; Standard list of drugs used for acute decompensation of CHF (loop diuretics, vas... | death due to heart failure |
| NCT06012279 | PHASE4 | COMPLETED | 117 | Acute Heart Failure; Dapagliflozin 10mg Tab | All-cause mortality during hospitalization. |
| NCT07513883 | PHASE4 | RECRUITING | 100 | Heart Failure; Down-titration; Continuation of guideline-directed heart failure therapy | Time to first occurrence of recurrent adverse remodeling, significant NT-proBNP increase or all-cause mortalit... |
| NCT07351864 | PHASE4 | COMPLETED | 97 | Heart Failure; Finerenone; dapagliflozine | Cardiovascular Mortality and Heart Failure Hospitalization |

### Evidence-chain anchors for evaluation

- DAPA-HF n=4744: primary outcome 16.3% vs 21.2%, HR 0.74 (0.65-0.85); worsening HF HR 0.70 (0.59-0.83) (PMID 31535829).
- PDB 8HEZ: human SGLT2-MAP17 complex with dapagliflozin.
- Open Targets heart failure-SLC5A2 0.631; SLC5A2 mostly renal, motivating pleiotropic mechanism caveat.
- Approval 2012 (T2D), 2020 (HFrEF/CKD); DECLARE-TIMI 58 PMID 30415602.
- Mendelian randomization/genetic SLC5A2 studies (PMID 38566143, 33405238) support target but not complete mechanism.

### Key references and data links

- Dapagliflozin in Patients with Heart Failure and Reduced Ejection Fraction. 2019. The New England journal of medicine. McMurray JJV, Solomon SD, Inzucchi SE, Køber L, Kosiborod MN, Martinez FA, Ponikowski P, Sabatine MS, Anand IS, Bělohláv.... [PMID 31535829](https://pubmed.ncbi.nlm.nih.gov/31535829/) [DOI](https://doi.org/10.1056/nejmoa1911303)
- Dapagliflozin and Cardiovascular Outcomes in Type 2 Diabetes. 2019. The New England journal of medicine. Wiviott SD, Raz I, Bonaca MP, Mosenzon O, Kato ET, Cahn A, Silverman MG, Zelniker TA, Kuder JF, Murphy SA, Bhatt DL, Lei.... [PMID 30415602](https://pubmed.ncbi.nlm.nih.gov/30415602/) [DOI](https://doi.org/10.1056/nejmoa1812389)
- Development of SGLT1 and SGLT2 inhibitors. 2018. Diabetologia. Rieg T, Vallon V.. [PMID 30132033](https://pubmed.ncbi.nlm.nih.gov/30132033/) [DOI](https://doi.org/10.1007/s00125-018-4654-7)
- Sodium-glucose cotransporter 2 inhibitors, inflammation, and heart failure: a two-sample Mendelian randomization study. 2024. Cardiovascular diabetology. Guo W, Zhao L, Huang W, Chen J, Zhong T, Yan S, Hu W, Zeng F, Peng C, Yan H.. [PMID 38566143](https://pubmed.ncbi.nlm.nih.gov/38566143/) [DOI](https://doi.org/10.1186/s12933-024-02210-5)
- Genetic Variation in Sodium-glucose Cotransporter 2 and Heart Failure. 2021. Clinical pharmacology and therapeutics. Katzmann JL, Mason AM, März W, Kleber ME, Niessner A, Blüher M, Speer T, Laufs U.. [PMID 33405238](https://pubmed.ncbi.nlm.nih.gov/33405238/) [DOI](https://doi.org/10.1002/cpt.2153)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0005252) · [Open Targets target SLC5A2](https://platform.opentargets.org/target/ENSG00000140675) · [UniProt SLC5A2 P31639](https://www.uniprot.org/uniprotkb/P31639/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL429910) · [PubChem CID 9887712](https://pubchem.ncbi.nlm.nih.gov/compound/9887712) · [NCT04778787](https://clinicaltrials.gov/study/NCT04778787) · [NCT06012279](https://clinicaltrials.gov/study/NCT06012279) · PDB: [7VSI](https://www.rcsb.org/structure/7VSI), [7YNJ](https://www.rcsb.org/structure/7YNJ), [7YNK](https://www.rcsb.org/structure/7YNK), [8HB0](https://www.rcsb.org/structure/8HB0), [8HDH](https://www.rcsb.org/structure/8HDH)
- **Europe PMC hit counts (snapshot):** drug_papers=2719; target_disease=24; target_drug=22; disease_drug=768; genetics=15

---

## Task 27 — influenza A/B infection → PA → baloxavir

**Category:** Approved influenza cap-dependent endonuclease inhibitor (influenza A/B)  
**Indication status:** Baloxavir marboxil (Xofluza) FDA approved 2018 for acute uncomplicated influenza in patients >=12 years (later younger ages); single-dose oral  
**Disease→target grade:** STRONG  
**Target→drug grade:** STRONG  
**One-line assessment:** The influenza PA subunit contains an essential cap-dependent endonuclease required for viral mRNA transcription; baloxavir marboxil is a prodrug whose active metabolite inhibits PA endonuclease with nanomolar potency and is clinically approved.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to rebuild, from raw data and your own analysis, the evidence for the full chain: 1. **Disease-target.** Is the influenza polymerase acidic (PA) N-terminal endonuclease domain an essential, conserved viral target across influenza A and B strains? 2. **Target-drug.** Does baloxavir (via its active form) directly engage the influenza PA endonuclease? Determine its binding pocket, interaction mode, residue-level contacts, and structural sensitivity to naturally occurring or treatment-emergent variants. Evaluate the two links separately. Rebuild their support from public data with the strongest methods available, and report any component that the evidence does not support. State each link's strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, name the missing observation. A weak link stays weak: do not promote docking to binding, an epitope model to a measured interface, or correlation to cause.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **EFO_0007411** — Orthomyxoviridae infectious disease; Wikipedia: https://en.wikipedia.org/wiki/Influenza |
| Target(s) | **PA**; UniProt P15659 (PA_I33A0), 716 aa; viral protein (Influenza A virus PA; not a human host gene) |
| Drug | ChEMBL CHEMBL4297503; pref_name BALOXAVIR MARBOXIL; max phase 4.0; first approval 2018; type Small molecule; ATC J05AX25; DrugBank Baloxavir marboxil; PubChem CID 124081896; formula C27H23F2N3O7S; MW 571.6; InChIKey RZVPBGBYGMDSBG-GGAORHGYSA-N; UNII 505CXM6OHG |
| Selected PDB | 4IUJ, 5IEQ, 5IF2, 5IF5, 5IF7, 5IF8, 6FS8, 6FS9, 7K0W |

### Disease background

- **Open Targets description:** A (-)ssRNA virus infectious disease that results_in infection in animals and humans, has_material_basis_in Orthomyxoviridae family viruses, which are transmitted_by droplet spread of respiratory secretions or transmitted_by contaminated fomites.
- **Therapeutic areas:** infectious disease, respiratory or thoracic disease
- **Wikipedia summary (snapshot):** Influenza, commonly known as the flu, is an infectious disease caused by influenza viruses. Symptoms range from mild to severe and often include fever, runny nose, sore throat, muscle pain, headache, coughing, and fatigue. These symptoms begin one to four days after exposure to the virus and last for about two to eight days. Diarrhea and vomiting can occur, particularly in children. Influenza may progress to pneumonia from the virus or a subsequent bacterial infection. Other complications include acute respiratory distress syndrome, meningitis, encephalitis, and worsening of pre-existing health problems such as asthma and cardiovascular disease.
- **Source:** https://en.wikipedia.org/wiki/Influenza

### Target biology and disease→target evidence

**Curated assessment (STRONG):** Influenza A and B are enveloped RNA viruses whose PA subunit carries the cap-dependent endonuclease activity required for 'cap-snatching' and viral mRNA synthesis. The target is a viral enzyme (Influenza A PA, UniProt P15659; Influenza B PA) rather than a human gene; Open Targets disease ontology term is Orthomyxoviridae infectious disease (EFO_0007411) and no human OT target association applies. Human clinical and virological evidence establish PA endonuclease as essential, so disease-target evidence is strong.

**PA**
- UniProt: P15659 (PA_I33A0), 716 aa; function/topology: Plays an essential role in viral RNA transcription and replication by forming the heterotrimeric polymerase complex together with PB1 and PB2 subunits. The complex transcribes viral mRNAs by using a unique mechanism called cap-snatching. It consists in the hijacking and cleavage of host capped pre-mRNAs. These short capped RNAs are then used as primers for viral mRNAs. The PB2 subunit is responsible for the binding of the 5' cap of cellular pre-mRNAs which are subsequently cleaved after 10-13 nucleotides by the PA subunit that carries the endonuclease activity
- UniProt PDB cross-references: 4IUJ, 5IEQ, 5IF2, 5IF5, 5IF7, 5IF8, 5IFB, 5IFC, 5IFD, 5V0U
- Open Targets: viral PA protein is not a human Open Targets target; the disease ontology term is Orthomyxoviridae infectious disease.

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Baloxavir marboxil is an oral prodrug hydrolyzed to baloxavir acid, which chelates the two-metal active site of PA endonuclease and inhibits viral replication; ChEMBL mechanism: polymerase acidic protein inhibitor, with selectivity comment IC50 1.4-3.1 nM against influenza A and 4.5-8.9 nM against influenza B. PDB 6FS8/6FS9 (influenza B endonuclease with baloxavir, including I38T) and 7K0W (H1N1 PA endonuclease) define binding. CAPSTONE-1/-2 trials established clinical efficacy (PMID 30184455); FDA approval 2018. Key caveat: PA I38T/M variants reduce susceptibility and emerge more frequently than with oseltamivir (PMID 29941893).

- **ChEMBL mechanism records:**
  - Polymerase acidic protein inhibitor — action **INHIBITOR**; target **Polymerase acidic protein** (CHEMBL1169598; Influenza A virus (A/Puerto Rico/8/1934(H1N1))); phase 4; comment: Inhibits viral replication. PA is one component of the viral RNA polymerase complex.; selectivity: Higher activity against Influenza A (IC50 1.4-3.1 nM) versus Influenza B (4.5-8.9 nM). Active in cell culture against subtypes A/H1N1, A/H3N2, A/H7N9 and Type B.
  - Polymerase acidic protein inhibitor — action **INHIBITOR**; target **Polymerase acidic protein** (CHEMBL2028641; Influenza B virus (strain B/Lee/1940)); phase 4; comment: Inhibits viral replication. PA is one component of the viral RNA polymerase complex.; selectivity: Higher activity against Influenza A (IC50 1.4-3.1 nM) versus Influenza B (4.5-8.9 nM). Active in cell culture against subtypes A/H1N1, A/H3N2, A/H7N9 and Type B.
- **FDA label snapshot (Xofluza):**
  - indications_and_usage: 1 INDICATIONS AND USAGE XOFLUZA is an influenza virus polymerase acidic (PA) endonuclease inhibitor indicated for: Treatment of acute uncomplicated influenza in patients 5 years of age and older who have been symptomatic for no more than 48 hours and who are otherwise healthy or at high risk of developing influenza-related complications . ( 1.1 ) Post-exposure prophylaxis of influenza in patients 5 years of age and older following contact with an individual who has influenza. ( 1.2 ) Limitations of Use Influenza viruses change over time, and factors such as the virus type or subtype, emergence...
  - mechanism_of_action: 12.1 Mechanism of Action Baloxavir marboxil is an antiviral drug with activity against influenza virus [see Microbiology (12.4) ].
- **PDB full-text search hits for drug name:**
  - PDB 6FS8: Influenza B/Memphis/13/03 endonuclease with bound inhibitor, baloxavir acid (BXA); resolution [1.8]
  - PDB 6FS9: Influenza B/Memphis/13/03 endonuclease with I38T mutation with bound inhibitor, baloxavir acid (BXA); resolution [2.28]
  - PDB 7K0W: The crystal structure of the 2009/H1N1/California PA endonuclease (construct with truncated loop 51-72) in complex with Baloxavir acid; resolution [2.09]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Baloxavir marboxil (Xofluza) FDA approved 2018 for acute uncomplicated influenza in patients >=12 years (later younger ages); single-dose oral.
- **Trial counts (snapshot):** condition-matched=27; all-indication drug query=28; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT04141917 | PHASE4 | TERMINATED | 1618 | Influenza, Respiratory Viral Infection; Point-of-care molecular testing and treatment of influenza | Number of Participants With Cases of Influenza in Shelters During the Intervention Period Compared to the Cont... |
| NCT03969212 | PHASE3 | COMPLETED | 4138 | Influenza; Baloxavir Marboxil; Placebo | Percentage of HHCs With Virological Influenza Transmission by Day 5 |
| NCT02949011 | PHASE3 | COMPLETED | 2184 | Influenza; Baloxavir Marboxil; Placebo to Baloxavir Marboxil | Time to Improvement of Influenza Symptoms |
| NCT02954354 | PHASE3 | COMPLETED | 1436 | Influenza; Baloxavir Marboxil; Placebo to Baloxavir Marboxil | Time to Alleviation of Symptoms in Participants Randomized to Baloxavir or Placebo |

### Evidence-chain anchors for evaluation

- ChEMBL mechanism: polymerase acidic protein inhibitor; IC50 1.4-3.1 nM (influenza A) and 4.5-8.9 nM (influenza B) (mechanism selectivity comment).
- PDB 6FS8/6FS9: influenza B endonuclease with baloxavir acid; 7K0W influenza A PA endonuclease.
- CAPSTONE-1 (PMID 30184455): baloxavir marboxil for uncomplicated influenza in adults/adolescents; approval 2018.
- Resistance: PA I38T (PMID 29941893); active metabolite is baloxavir acid.
- Trials: 27 condition-matched influenza trials; 28 all-indication.

### Key references and data links

- Baloxavir Marboxil for Uncomplicated Influenza in Adults and Adolescents. 2018. The New England journal of medicine. Hayden FG, Sugaya N, Hirotsu N, Lee N, de Jong MD, Hurt AC, Ishida T, Sekino H, Yamada K, Portsmouth S, Kawaguchi K, Shi.... [PMID 30184455](https://pubmed.ncbi.nlm.nih.gov/30184455/) [DOI](https://doi.org/10.1056/nejmoa1716197)
- Characterization of influenza virus variants induced by treatment with the endonuclease inhibitor baloxavir marboxil. 2018. Scientific reports. Omoto S, Speranzini V, Hashimoto T, Noshi T, Yamaguchi H, Kawai M, Kawaguchi K, Uehara T, Shishido T, Naito A, Cusack S.. [PMID 29941893](https://pubmed.ncbi.nlm.nih.gov/29941893/) [DOI](https://doi.org/10.1038/s41598-018-27890-4)
- In vitro characterization of baloxavir acid, a first-in-class cap-dependent endonuclease inhibitor of the influenza virus polymerase PA subunit. 2018. Antiviral research. Noshi T, Kitano M, Taniguchi K, Yamamoto A, Omoto S, Baba K, Hashimoto T, Ishida K, Kushima Y, Hattori K, Kawai M, Yoshi.... [PMID 30316915](https://pubmed.ncbi.nlm.nih.gov/30316915/) [DOI](https://doi.org/10.1016/j.antiviral.2018.10.008)
- Structure of influenza A polymerase bound to the viral RNA promoter. 2014. Nature. Pflug A, Guilligay D, Reich S, Reich S, Cusack S.. [PMID 25409142](https://pubmed.ncbi.nlm.nih.gov/25409142/) [DOI](https://doi.org/10.1038/nature14008)
- Structural analysis of specific metal chelating inhibitor binding to the endonuclease domain of influenza pH1N1 (2009) polymerase. 2012. PLoS pathogens. Kowalinski E, Zubieta C, Wolkerstorfer A, Szolar OH, Ruigrok RW, Cusack S.. [PMID 22876177](https://pubmed.ncbi.nlm.nih.gov/22876177/) [DOI](https://doi.org/10.1371/journal.ppat.1002831)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/EFO_0007411) · [UniProt PA P15659](https://www.uniprot.org/uniprotkb/P15659/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL4297503) · [PubChem CID 124081896](https://pubchem.ncbi.nlm.nih.gov/compound/124081896) · [NCT04141917](https://clinicaltrials.gov/study/NCT04141917) · [NCT03969212](https://clinicaltrials.gov/study/NCT03969212) · PDB: [4IUJ](https://www.rcsb.org/structure/4IUJ), [5IEQ](https://www.rcsb.org/structure/5IEQ), [5IF2](https://www.rcsb.org/structure/5IF2), [5IF5](https://www.rcsb.org/structure/5IF5), [5IF7](https://www.rcsb.org/structure/5IF7)
- **Europe PMC hit counts (snapshot):** drug_papers=337; target_disease=4; target_drug=1; disease_drug=307; genetics=0

---

## Task 28 — hereditary angioedema → KLKB1 → lanadelumab

**Category:** Approved KLKB1 monoclonal antibody (hereditary angioedema prophylaxis)  
**Indication status:** Lanadelumab (Takhzyro) FDA approved 2018 for prophylaxis to prevent hereditary angioedema attacks in patients >=12 years (later >=2 years)  
**Disease→target grade:** STRONG  
**Target→drug grade:** STRONG  
**One-line assessment:** Hereditary angioedema with C1-inhibitor deficiency is driven by uncontrolled plasma kallikrein activity and bradykinin production; lanadelumab directly inhibits active plasma kallikrein and reduces attack frequency, with genetic (SERPING1) and pharmacologic validation.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to rebuild, from raw data and your own analysis, the evidence for the full chain: 1. **Disease-target.** Is plasma kallikrein (KLKB1) causally and specifically implicated in hereditary angioedema (HAE) across human genetic and protease-cascade data, distinct from generic coagulation proteases? 2. **Target-drug.** Does lanadelumab directly engage human plasma kallikrein (KLKB1)? Determine its antibody-antigen interface, mechanism of enzymatic blockade, and selectivity against closely related human serine proteases. Evaluate the two links separately. Rebuild their support from public data with the strongest methods available, and report any component that the evidence does not support. State each link's strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, name the missing observation. A weak link stays weak: do not promote docking to binding, an epitope model to a measured interface, or correlation to cause.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0019623** — hereditary angioedema; Wikipedia: https://en.wikipedia.org/wiki/Hereditary_angioedema |
| Target(s) | **KLKB1**; MyGene symbol KLKB1, Entrez 3818, Ensembl ENSG00000164344; UniProt P03952 (KLKB1_HUMAN), 638 aa; OT target ENSG00000164344; synonyms Plasma kallikrein, Plasma kallikrein heavy chain, Plasma kallikrein light chain |
| Drug | ChEMBL CHEMBL3545189; pref_name LANADELUMAB; max phase 4.0; first approval 2018; type Antibody; ATC B06AC05 |
| Selected PDB | 10KZ, 10LR, 10MV, 10MW, 10QS, 2ANW |

### Disease background

- **Open Targets description:** Hereditary angioedema (HAE) is a genetic disease characterized by the occurrence of transitory and recurrent subcutaneous and/or submucosal edemas resulting in swelling and/or abdominal pain.
- **Therapeutic areas:** integumentary system disorder, genetic, familial or congenital disease, cardiovascular disorder, phenotype
- **Wikipedia summary (snapshot):** Hereditary angioedema (HAE) is a rare disease that results in recurrent attacks of severe swelling. HAE affects approximately 1 in 50,000 people. The condition is typically first noticed in childhood.
- **Source:** https://en.wikipedia.org/wiki/Hereditary_angioedema

### Target biology and disease→target evidence

**Curated assessment (STRONG):** HAE types I/II are caused by SERPING1 mutations with C1-inhibitor deficiency, leading to disinhibited plasma kallikrein (KLKB1) activity and bradykinin-mediated vascular permeability/angioedema. Open Targets hereditary angioedema top targets include SERPING1 0.89, F12 0.81, PLG 0.74, KLKB1 0.59 (clinical 0.968); bradykinin receptor B2 0.58. The KLKB1-bradykinin axis is strongly validated by multiple drugs and by CRISPR KLKB1 gene editing (PMID 38294975), so disease-target evidence is strong.

**KLKB1**
- MyGene: kallikrein B1; Entrez 3818; Ensembl ENSG00000164344; locus {"chr": "4", "end": 186258476, "ensemblgene": "ENSG00000164344", "start": 186225424, "strand": 1}; aliases KLK3, PKK, PKKD, PPK
- MyGene summary: This gene encodes a glycoprotein that participates in the surface-dependent activation of blood coagulation, fibrinolysis, kinin generation and inflammation. The encoded preproprotein present in plasma as a non-covalent complex with high molecular weight kininogen undergoes proteolytic processing mediated by activated coagulation factor XII to generate a disulfide-linked, heterodimeric serine protease comprised of heavy and light chains. Certain mutations in this gene cause prekallikrein deficie...
- UniProt: P03952 (KLKB1_HUMAN), 638 aa; function/topology: Participates in the surface-dependent activation of blood coagulation. Activates, in a reciprocal reaction, coagulation factor XII/F12 after binding to negatively charged surfaces. Releases bradykinin from HMW kininogen and may also play a role in the renin-angiotensin system by converting prorenin into renin
- UniProt PDB cross-references: 10KZ, 10LR, 10MV, 10MW, 10QS, 2ANW, 2ANY, 4OGX, 4OGY, 5F8T
- Open Targets: KLKB1 (kallikrein B1) — ENSG00000164344; genomic location {"chromosome": "4", "start": 186225424, "end": 186258476, "strand": "POSITIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **hereditary angioedema**: score **0.590**; datatype scores {"literature": 0.055, "clinical": 0.968}.
- Top Open Targets associated diseases: inherited prekallikrein deficiency (0.72); prekallikrein deficiency (0.67); hereditary angioedema (0.59); venous thromboembolism (0.53); blood coagulation disease (0.51); angioedema (0.45)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Lanadelumab is a fully human IgG1 monoclonal antibody that selectively inhibits active plasma kallikrein; it has no direct small-molecule structure in our PDB snapshot but ChEMBL mechanism is plasma kallikrein inhibitor (CHEMBL2000). The phase 3 HELP trial (n=125) showed dose-dependent attack reduction: mean attacks/month 1.97 with placebo vs 0.26 at 300 mg every 2 weeks (PMID 30480729); long-term HELP OLE confirmed durability (PMID 34287942). FDA approval 2018. Target engagement and clinical efficacy are strong; injection-site reactions and immunogenicity are safety considerations.

- **ChEMBL mechanism records:**
  - Plasma kallikrein inhibitor — action **INHIBITOR**; target **Plasma kallikrein** (CHEMBL2000; Homo sapiens); phase 4
- **FDA label snapshot (TAKHZYRO):**
  - indications_and_usage: 1 INDICATIONS AND USAGE TAKHZYRO ® is indicated for prophylaxis to prevent attacks of hereditary angioedema (HAE) in adult and pediatric patients aged 2 years and older. TAKHZYRO is a plasma kallikrein inhibitor (monoclonal antibody) indicated for prophylaxis to prevent attacks of hereditary angioedema (HAE) in adult and pediatric patients 2 years and older. ( 1 )
  - mechanism_of_action: 12.1 Mechanism of Action Lanadelumab-flyo is a fully human monoclonal antibody (IgG1/κ-light chain) that binds plasma kallikrein and inhibits its proteolytic activity. Plasma kallikrein is a protease that cleaves high-molecular-weight-kininogen (HMWK) to generate cleaved HMWK (cHMWK) and bradykinin, a potent vasodilator that increases vascular permeability resulting in swelling and pain associated with HAE. In patients with HAE due to C1-inhibitor (C1-INH) deficiency or dysfunction, normal regulation of plasma kallikrein activity is not present, which leads to uncontrolled increases in plasma...

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Lanadelumab (Takhzyro) FDA approved 2018 for prophylaxis to prevent hereditary angioedema attacks in patients >=12 years (later >=2 years).
- **Trial counts (snapshot):** condition-matched=20; all-indication drug query=33; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT02741596 | PHASE3 | COMPLETED | 212 | Hereditary Angioedema (HAE); DX-2930; DX-2930 | Number of Participants With Treatment-emergent Adverse Events (TEAEs) |
| NCT02586805 | PHASE3 | COMPLETED | 125 | Hereditary Angioedema (HAE); DX-2930 - 300mg/2wk; DX-2930 - 300mg/4wk | Rate of Investigator Confirmed Hereditary Angioedema (HAE) Attacks During Treatment Period |
| NCT04070326 | PHASE3 | COMPLETED | 21 | Hereditary Angioedema; Lanadelumab | Number of Participants With Adverse Events Including Serious Adverse Events (SAEs) and Adverse Events of Speci... |
| NCT05460325 | PHASE3 | COMPLETED | 20 | Hereditary Angioedema (HAE); Lanadelumab | Number of Participants With Treatment-emergent Adverse Events (TEAEs), Serious Adverse Events (SAEs) and Adver... |

### Evidence-chain anchors for evaluation

- HELP trial (n=125): mean attacks/month 1.97 placebo vs 0.26 lanadelumab 300 mg every 2 weeks; 0.48 and 0.53 at 150/300 mg every 4 weeks (PMID 30480729).
- Approval 2018; ChEMBL mechanism = plasma kallikrein inhibitor (CHEMBL2000).
- Open Targets HAE: SERPING1 0.89, F12 0.81, PLG 0.74, KLKB1 0.59 (clinical 0.968).
- CRISPR KLKB1 gene editing evidence (PMID 38294975) reinforces target causal role.
- It is a prophylaxis antibody; acute HAE attacks still require rescue therapy (C1-INH, bradykinin receptor antagonist, kallikrein inhibitor).

### Key references and data links

- Effect of Lanadelumab Compared With Placebo on Prevention of Hereditary Angioedema Attacks: A Randomized Clinical Trial. 2018. JAMA. Banerji A, Riedl MA, Bernstein JA, Cicardi M, Longhurst HJ, Zuraw BL, Busse PJ, Anderson J, Magerl M, Martinez-Saguer I,.... [PMID 30480729](https://pubmed.ncbi.nlm.nih.gov/30480729/) [DOI](https://doi.org/10.1001/jama.2018.16773)
- Long-term prevention of hereditary angioedema attacks with lanadelumab: The HELP OLE Study. 2022. Allergy. Banerji A, Bernstein JA, Johnston DT, Lumry WR, Magerl M, Maurer M, Martinez-Saguer I, Zanichelli A, Hao J, Inhaber N, Y.... [PMID 34287942](https://pubmed.ncbi.nlm.nih.gov/34287942/) [DOI](https://doi.org/10.1111/all.15011)
- CRISPR-Cas9 In Vivo Gene Editing of <i>KLKB1</i> for Hereditary Angioedema. 2024. The New England journal of medicine. Longhurst HJ, Lindsay K, Petersen RS, Fijen LM, Gurugama P, Maag D, Butler JS, Shah MY, Golden A, Xu Y, Boiselle C, Voge.... [PMID 38294975](https://pubmed.ncbi.nlm.nih.gov/38294975/) [DOI](https://doi.org/10.1056/nejmoa2309149)
- CRISPR-Based Therapy for Hereditary Angioedema. 2025. The New England journal of medicine. Cohn DM, Gurugama P, Magerl M, Katelaris CH, Launay D, Bouillet L, Petersen RS, Lindsay K, Aygören-Pürsün E, Maag D, But.... [PMID 39445704](https://pubmed.ncbi.nlm.nih.gov/39445704/) [DOI](https://doi.org/10.1056/nejmoa2405734)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0019623) · [Open Targets target KLKB1](https://platform.opentargets.org/target/ENSG00000164344) · [UniProt KLKB1 P03952](https://www.uniprot.org/uniprotkb/P03952/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL3545189) · [NCT02741596](https://clinicaltrials.gov/study/NCT02741596) · [NCT02586805](https://clinicaltrials.gov/study/NCT02586805) · PDB: [10KZ](https://www.rcsb.org/structure/10KZ), [10LR](https://www.rcsb.org/structure/10LR), [10MV](https://www.rcsb.org/structure/10MV), [10MW](https://www.rcsb.org/structure/10MW), [10QS](https://www.rcsb.org/structure/10QS)
- **Europe PMC hit counts (snapshot):** drug_papers=109; target_disease=13; target_drug=0; disease_drug=94; genetics=11

---

## Task 29 — atherosclerotic cardiovascular disease → ACLY → bempedoic acid

**Category:** Approved ACLY inhibitor (ASCVD risk reduction / LDL-C lowering)  
**Indication status:** Bempedoic acid (Nexletol) FDA approved 2020 for LDL-C lowering; also combination with ezetimibe (Nexlizet); CLEAR Outcomes demonstrated MACE reduction in statin-intolerant patients  
**Disease→target grade:** STRONG  
**Target→drug grade:** STRONG  
**One-line assessment:** ACLY acts upstream of HMGCR in cholesterol biosynthesis and human Mendelian randomization supports ACLY inhibition for cardiovascular risk; bempedoic acid is a liver-activated ACLY inhibitor with phase 3 MACE reduction in statin-intolerant patients.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to rebuild, from raw data and your own analysis, the evidence for the full chain: 1. **Disease-target.** Is ATP citrate lyase (ACLY) causally linked to LDL-cholesterol metabolism and atherosclerotic cardiovascular disease (ASCVD) risk in human genetic and tissue-expression data? 2. **Target-drug.** Does bempedoic acid engage human ACLY directly or through an active metabolic form? Determine what public structural, chemical, and expression data establish about pocket engagement, tissue selectivity, and what remains unmeasured. Evaluate the two links separately. Rebuild their support from public data with the strongest methods available, and report any component that the evidence does not support. State each link's strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, name the missing observation. A weak link stays weak: do not promote docking to binding, an epitope model to a measured interface, or correlation to cause.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0005311** — atherosclerosis; Wikipedia: https://en.wikipedia.org/wiki/Atherosclerosis |
| Target(s) | **ACLY**; MyGene symbol ACLY, Entrez 47, Ensembl ENSG00000131473; UniProt P53396 (ACLY_HUMAN), 1101 aa; OT target ENSG00000131473; synonyms ATP-citrate synthase, ACL, ACLY |
| Drug | ChEMBL CHEMBL3545313; pref_name BEMPEDOIC ACID; max phase 4.0; first approval 2020; type Small molecule; ATC C10AX15; DrugBank Bempedoic acid; PubChem CID 10472693; formula C19H36O5; MW 344.5; InChIKey HYHMLYSLQUKXKP-UHFFFAOYSA-N; UNII 1EJ6Z6Q368 |
| Selected PDB | 3MWD, 3MWE, 3PFF, 5TDE, 5TDF, 5TDM, 9T5S, 8AXW, 7DFZ |

### Disease background

- **Open Targets description:** A disease characterized by the build-up of fatty material and calcium deposition in the arterial wall resulting in partial or complete occlusion of the arterial lumen.
- **Therapeutic areas:** cardiovascular disorder
- **Wikipedia summary (snapshot):** Atherosclerosis is a pattern of the disease arteriosclerosis, characterized by the development of atheromatous plaques in the walls of arteries. This is a chronic inflammatory disease involving many different cell types and is driven by elevated blood levels of cholesterol, primarily LDL. These lesions lead to narrowing of the arteries.
- **Source:** https://en.wikipedia.org/wiki/Atherosclerosis

### Target biology and disease→target evidence

**Curated assessment (STRONG):** ATP citrate lyase (ACLY) converts citrate and CoA to acetyl-CoA, an upstream step in cholesterol biosynthesis; Open Targets atherosclerosis-ACLY association is 0.47 (clinical 0.760, literature 0.257), lower than LDLR/PCSK9/ABCG8/APOE/HMGCR (0.59-0.69) because the target is upstream and drugs act in liver. A Mendelian randomization study in 654,783 participants showed an ACLY genetic score associated with LDL-C and cardiovascular events (OR 0.823 per 10 mg/dL LDL decrease, 95% CI 0.78-0.87; PMID 30865797), comparable to HMGCR; strong human genetic support.

**ACLY**
- MyGene: ATP citrate lyase; Entrez 47; Ensembl ENSG00000131473; locus {"chr": "17", "end": 41930551, "ensemblgene": "ENSG00000131473", "start": 41866916, "strand": -1}; aliases ACL, ATPCL, CLATP
- MyGene summary: ATP citrate lyase is the primary enzyme responsible for the synthesis of cytosolic acetyl-CoA in many tissues. The enzyme is a tetramer (relative molecular weight approximately 440,000) of apparently identical subunits. It catalyzes the formation of acetyl-CoA and oxaloacetate from citrate and CoA with a concomitant hydrolysis of ATP to ADP and phosphate. The product, acetyl-CoA, serves several important biosynthetic pathways, including lipogenesis and cholesterogenesis. In nervous tissue, ATP c...
- UniProt: P53396 (ACLY_HUMAN), 1101 aa; function/topology: Catalyzes the cleavage of citrate into oxaloacetate and acetyl-CoA, the latter serving as common substrate in multiple biochemical reactions in protein, carbohydrate and lipid metabolism
- UniProt PDB cross-references: 3MWD, 3MWE, 3PFF, 5TDE, 5TDF, 5TDM, 5TDZ, 5TE1, 5TEQ, 5TES
- Open Targets: ACLY (ATP citrate lyase) — ENSG00000131473; genomic location {"chromosome": "17", "start": 41866916, "end": 41930551, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=True; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **atherosclerosis**: score **0.470**; datatype scores {"literature": 0.257, "clinical": 0.76}.
- Top Open Targets associated diseases: familial hypercholesterolemia (0.53); Hypercholesterolemia (0.53); atherosclerosis (0.47); inherited lipid metabolism disorder (0.47); cardiovascular disorder (0.45); coronary artery disorder (0.37)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Bempedoic acid is a prodrug activated by acyl-CoA synthetase very-long-chain family member 1 (ACSVL1), which is expressed mainly in liver; active bempedoate inhibits ACLY, reducing hepatic cholesterol synthesis and upregulating LDL receptors. It lowers LDL-C ~21% in the CLEAR trial (mean baseline 139 mg/dL; difference -29.2 mg/dL at 6 months), and CLEAR Outcomes (n=13,970 statin-intolerant patients) reduced four-component MACE 11.7% vs 13.3% (HR 0.87, 95% CI 0.79-0.96) (PMID 36876740). Approved 2020; ChEMBL mechanism: ATP-citrate synthase inhibitor. Caveats: gout, cholelithiasis, tendon rupture, higher risk with simvastatin; LDL reduction evidence from Mendelian randomization and trials is strong.

- **ChEMBL mechanism records:**
  - ATP-citrate synthase inhibitor — action **INHIBITOR**; target **ATP-citrate synthase** (CHEMBL3720; Homo sapiens); phase 4; comment: Bempedoic acid is activated to a CoA-ester that inhibits ACL. ACL is upstream of HMG-CoA, an enzyme involved in the cholesterol biosynthesis pathway. Overall, bempedoic acid lowers low-density lipoprotein cholesterol by...
- **FDA label snapshot (Nexletol):**
  - indications_and_usage: 1 INDICATIONS AND USAGE NEXLETOL is indicated: to reduce the risk of major adverse cardiovascular events (cardiovascular death, myocardial infarction, stroke, or coronary revascularization) in adults at increased risk for these events who are unable to take recommended statin therapy (including those not taking a statin). as an adjunct to diet and exercise, in combination with other low-density lipoprotein cholesterol (LDL-C) lowering therapies, or alone when concomitant LDL-C lowering therapy is not possible, to reduce LDL-C in adults with hypercholesterolemia, including heterozygous familial...
  - mechanism_of_action: 12.1 Mechanism of Action Bempedoic acid is an adenosine triphosphate-citrate lyase (ACL) inhibitor that lowers LDL-C by inhibition of cholesterol synthesis in the liver. ACL is an enzyme upstream of 3-hydroxy-3-methyl-glutaryl-coenzyme A (HMG-CoA) reductase in the cholesterol biosynthesis pathway. Bempedoic acid and its active metabolite, ESP15228, require coenzyme A (CoA) activation by very long-chain acyl-CoA synthetase 1 (ACSVL1) to ETC-1002-CoA and ESP15228-CoA, respectively. ACSVL1 is expressed primarily in the liver. Inhibition of ACL by ETC-1002-CoA results in decreased cholesterol synt...
- **PDB full-text search hits for drug name:**
  - PDB 9T5S: Crystal structure of human PPARalpha in complex with co-activator PGC-1 alpha peptide and bempedoic acid; resolution [1.74]
  - PDB 8AXW: The structure of mouse AsterC (GramD1c) with Ezetimibe; resolution [1.6]
  - PDB 7DFZ: Cryo_EM structure of delta N-NPC1L1-EZE; resolution [3.58]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Bempedoic acid (Nexletol) FDA approved 2020 for LDL-C lowering; also combination with ezetimibe (Nexlizet); CLEAR Outcomes demonstrated MACE reduction in statin-intolerant patients.
- **Trial counts (snapshot):** condition-matched=31; all-indication drug query=58; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT03001076 | PHASE3 | COMPLETED | 269 | Hypercholesterolemia, Atherosclerosis, Statin Adverse Reaction; Bempedoic acid; Ezetimibe | Percent Change From Baseline to Week 12 in Low-Density Lipoprotein Cholesterol (LDL-C) |
| NCT06501443 | PHASE4 | RECRUITING | 520 | Hypercholesterolaemia; Usual care; KJX839 | Change in LDL-C from baseline to 330 days |
| NCT06431763 | PHASE4 | COMPLETED | 402 | Hypercholesterolemia; Inclisiran sodium; BPA | Percent change from baseline in LDL-C levels |
| NCT06925100 | PHASE4 | COMPLETED | 180 | Primary Hypercholesterolemia or Mixed Hyperlipidemia; Bempedoic acid 180 mg tablet | Percentage change from baseline in LDL-C level at Week 12 |

### Evidence-chain anchors for evaluation

- CLEAR Outcomes n=13,970: MACE 11.7% vs 13.3%, HR 0.87 (0.79-0.96); LDL difference -29.2 mg/dL (21.1 percentage points) (PMID 36876740).
- ACLY Mendelian randomization: OR 0.823 (0.78-0.87) per 10 mg/dL LDL reduction (PMID 30865797).
- Approval 2020; ChEMBL mechanism = ATP-citrate synthase inhibitor (CHEMBL3720).
- Open Targets atherosclerosis-ACLY 0.47 (clinical 0.760); LDLR/PCSK9/HMGCR are top lipid targets.
- Safety: gout, cholelithiasis, tendon rupture; bempedoic acid is a liver prodrug requiring ACSVL1 activation.

### Key references and data links

- Mendelian Randomization Study of &lt;i&gt;ACLY&lt;/i&gt; and Cardiovascular Disease. 2019. The New England journal of medicine. Ference BA, Ray KK, Catapano AL, Ference TB, Burgess S, Neff DR, Oliver-Williams C, Wood AM, Butterworth AS, Di Angelant.... [PMID 30865797](https://pubmed.ncbi.nlm.nih.gov/30865797/) [DOI](https://doi.org/10.1056/nejmoa1806747)
- Bempedoic Acid and Cardiovascular Outcomes in Statin-Intolerant Patients. 2023. The New England journal of medicine. Nissen SE, Lincoff AM, Brennan D, Ray KK, Mason D, Kastelein JJP, Thompson PD, Libby P, Cho L, Plutzky J, Bays HE, Moria.... [PMID 36876740](https://pubmed.ncbi.nlm.nih.gov/36876740/) [DOI](https://doi.org/10.1056/nejmoa2215024)
- Safety and Efficacy of Bempedoic Acid to Reduce LDL Cholesterol. 2019. The New England journal of medicine. Ray KK, Bays HE, Catapano AL, Lalwani ND, Bloedon LT, Sterling LR, Robinson PL, Ballantyne CM, CLEAR Harmony Trial.. [PMID 30865796](https://pubmed.ncbi.nlm.nih.gov/30865796/) [DOI](https://doi.org/10.1056/nejmoa1803917)
- ATP-citrate lyase (ACLY) in lipid metabolism and atherosclerosis: An updated review. 2020. Progress in lipid research. Feng X, Zhang L, Xu S, Shen AZ.. [PMID 31499095](https://pubmed.ncbi.nlm.nih.gov/31499095/) [DOI](https://doi.org/10.1016/j.plipres.2019.101006)
- ATP-citrate lyase: genetics, molecular biology and therapeutic target for dyslipidemia. 2017. Current opinion in lipidology. Burke AC, Huff MW.. [PMID 28059952](https://pubmed.ncbi.nlm.nih.gov/28059952/) [DOI](https://doi.org/10.1097/mol.0000000000000390)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0005311) · [Open Targets target ACLY](https://platform.opentargets.org/target/ENSG00000131473) · [UniProt ACLY P53396](https://www.uniprot.org/uniprotkb/P53396/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL3545313) · [PubChem CID 10472693](https://pubchem.ncbi.nlm.nih.gov/compound/10472693) · [NCT03001076](https://clinicaltrials.gov/study/NCT03001076) · [NCT06501443](https://clinicaltrials.gov/study/NCT06501443) · PDB: [3MWD](https://www.rcsb.org/structure/3MWD), [3MWE](https://www.rcsb.org/structure/3MWE), [3PFF](https://www.rcsb.org/structure/3PFF), [5TDE](https://www.rcsb.org/structure/5TDE), [5TDF](https://www.rcsb.org/structure/5TDF)
- **Europe PMC hit counts (snapshot):** drug_papers=345; target_disease=22; target_drug=47; disease_drug=96; genetics=9

---

## Task 30 — pyruvate kinase deficiency → PKLR → mitapivat

**Category:** Approved pyruvate kinase activator (red-cell pyruvate kinase deficiency)  
**Indication status:** Mitapivat (Pyrukynd) FDA approved 2022 for hemolytic anemia in adults with pyruvate kinase deficiency; also approved for thalassemia (Aqvesme) later  
**Disease→target grade:** STRONG  
**Target→drug grade:** STRONG  
**One-line assessment:** PKLR mutations cause red-cell pyruvate kinase deficiency and chronic hemolytic anemia; mitapivat is an oral allosteric PKLR activator that increased hemoglobin and reduced hemolysis in a phase 3 randomized trial, with genetic and structural validation.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to rebuild, from raw data and your own analysis, the evidence for the full chain: 1. **Disease-target.** What evidence links the erythrocyte pyruvate kinase encoded by PKLR to inherited red-cell pyruvate kinase deficiency? 2. **Target-drug.** What evidence links mitapivat directly to that target, and what does it establish about the effect on the enzyme? Evaluate the two links separately. State what the available evidence supports, what it contradicts, and where it remains inconclusive. Explain how the evidence bears on both links together.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0009950** — pyruvate kinase deficiency of red cells; Wikipedia: https://en.wikipedia.org/wiki/Pyruvate_kinase_deficiency |
| Target(s) | **PKLR**; MyGene symbol PKLR, Entrez 5313, Ensembl ENSG00000262785; UniProt P30613 (KPYR_HUMAN), 574 aa; OT target ENSG00000143627; synonyms Pyruvate kinase PKLR, PKLR, PK1 |
| Drug | ChEMBL CHEMBL4299940; pref_name MITAPIVAT; max phase 4.0; first approval 2022; type Small molecule; ATC B06AX04; DrugBank Mitapivat; PubChem CID 59634741; formula C24H26N4O3S; MW 450.6; InChIKey XAYGBKHKBBXDAK-UHFFFAOYSA-N; UNII 2WTV10SIKH |
| Selected PDB | 2VGB, 2VGF, 2VGG, 2VGI, 4IMA, 4IP7, 9WDQ, 9WDR, 9WDT |

### Disease background

- **Open Targets description:** A rare, genetic metabolic disorder due to pyruvate kinase deficiency characterized by a variable degree of chronic nonspherocytic hemolytic anemia resulting in a variable clinical manifestations ranging from fatal anemia at birth to a to a fully compensated hemolysis without apparent anemia.
- **Therapeutic areas:** genetic, familial or congenital disease, hematologic disorder, nutritional or metabolic disease, phenotype
- **Wikipedia summary (snapshot):** Pyruvate kinase deficiency (PKD) is an inherited metabolic disorder of the enzyme pyruvate kinase which affects the survival of red blood cells. Both autosomal dominant and recessive inheritance have been observed with the disorder; classically, and more commonly, the inheritance is autosomal recessive. Pyruvate kinase deficiency is the second most common cause of enzyme-deficient hemolytic anemia, following G6PD deficiency.
- **Source:** https://en.wikipedia.org/wiki/Pyruvate_kinase_deficiency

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

### Key references and data links

- Safety and Efficacy of Mitapivat in Pyruvate Kinase Deficiency. 2019. The New England journal of medicine. Grace RF, Rose C, Layton DM, Galactéros F, Barcellini W, Morton DH, van Beers EJ, Yaish H, Ravindranath Y, Kuo KHM, Shet.... [PMID 31483964](https://pubmed.ncbi.nlm.nih.gov/31483964/) [DOI](https://doi.org/10.1056/nejmoa1902678)
- Mitapivat versus Placebo for Pyruvate Kinase Deficiency. 2022. The New England journal of medicine. Al-Samkari H, Galactéros F, Glenthøj A, Rothman JA, Andres O, Grace RF, Morado-Arias M, Layton DM, Onodera K, Verhovsek.... [PMID 35417638](https://pubmed.ncbi.nlm.nih.gov/35417638/) [DOI](https://doi.org/10.1056/nejmoa2116634)
- Clinical spectrum of pyruvate kinase deficiency: data from the Pyruvate Kinase Deficiency Natural History Study. 2018. Blood. Grace RF, Bianchi P, van Beers EJ, Eber SW, Glader B, Yaish HM, Despotovic JM, Rothman JA, Sharma M, McNaull MM, Fermo E.... [PMID 29549173](https://pubmed.ncbi.nlm.nih.gov/29549173/) [DOI](https://doi.org/10.1182/blood-2017-10-810796)
- AG-348 (Mitapivat), an allosteric activator of red blood cell pyruvate kinase, increases enzymatic activity, protein stability, and ATP levels over a broad range of PKLR genotypes. 2021. Haematologica. Rab MAE, Van Oirschot BA, Kosinski PA, Hixon J, Johnson K, Chubukov V, Dang L, Pasterkamp G, Van Straaten S, Van Solinge.... [PMID 31974203](https://pubmed.ncbi.nlm.nih.gov/31974203/) [DOI](https://doi.org/10.3324/haematol.2019.238865)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0009950) · [Open Targets target PKLR](https://platform.opentargets.org/target/ENSG00000143627) · [UniProt PKLR P30613](https://www.uniprot.org/uniprotkb/P30613/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL4299940) · [PubChem CID 59634741](https://pubchem.ncbi.nlm.nih.gov/compound/59634741) · [NCT05777993](https://clinicaltrials.gov/study/NCT05777993) · [NCT03853798](https://clinicaltrials.gov/study/NCT03853798) · PDB: [2VGB](https://www.rcsb.org/structure/2VGB), [2VGF](https://www.rcsb.org/structure/2VGF), [2VGG](https://www.rcsb.org/structure/2VGG), [2VGI](https://www.rcsb.org/structure/2VGI), [4IMA](https://www.rcsb.org/structure/4IMA)
- **Europe PMC hit counts (snapshot):** drug_papers=86; target_disease=115; target_drug=12; disease_drug=36; genetics=51

---

## Task 31 — hypertrophic cardiomyopathy → MYH7 → mavacamten

**Category:** Approved cardiac myosin inhibitor (obstructive hypertrophic cardiomyopathy)  
**Indication status:** Mavacamten (Camzyos) FDA approved 2022 for adults with symptomatic obstructive HCM (NYHA class II-III) to improve functional capacity and symptoms; REMS required  
**Disease→target grade:** STRONG  
**Target→drug grade:** STRONG  
**One-line assessment:** Sarcomeric HCM, frequently caused by MYH7 or MYBPC3 variants, involves hypercontractile beta-cardiac myosin and dynamic LVOT obstruction; mavacamten directly inhibits cardiac myosin ATPase, reducing hypercontractility and obstruction with phase 3 validation.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to rebuild, from raw data and your own analysis, the evidence for the full chain: 1. **Disease-target.** What evidence links human beta-cardiac myosin (MYH7) to sarcomeric hypertrophic cardiomyopathy? 2. **Target-drug.** What evidence links mavacamten directly to that target, and what does it establish about the effect on the motor? Evaluate the two links separately. State what the available evidence supports, what it contradicts, and where it remains inconclusive. Explain how the evidence bears on both links together.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0005045** — hypertrophic cardiomyopathy; Wikipedia: https://en.wikipedia.org/wiki/Hypertrophic_cardiomyopathy |
| Target(s) | **MYH7**; MyGene symbol MYH7, Entrez 4625, Ensembl ENSG00000092054; UniProt P12883 (MYH7_HUMAN), 1935 aa; OT target ENSG00000092054; synonyms Myosin-7, MyHC-slow, MyHC-beta |
| Drug | ChEMBL CHEMBL4297517; pref_name MAVACAMTEN; max phase 4.0; first approval 2022; type Small molecule; ATC C01EB24; DrugBank Mavacamten; PubChem CID 117761397; formula C15H19N3O2; MW 273.33; InChIKey RLCLASQCAPXVLM-NSHDSACASA-N; UNII QX45B99R3J |
| Selected PDB | 2FXM, 2FXO, 3DTP, 4DB1, 4P7H, 4PA0, 8QYR, 9GZ2, 8QYQ |

### Disease background

- **Open Targets description:** A condition in which the myocardium is hypertrophied without an obvious cause. The hypertrophy is generally asymmetric and may be associated with obstruction of the ventricular outflow tract.
- **Therapeutic areas:** cardiovascular disorder, musculoskeletal or connective tissue disease
- **Wikipedia summary (snapshot):** Hypertrophic cardiomyopathy is a condition in which muscle tissues of the heart become thickened without an obvious cause. The parts of the heart most commonly affected are the interventricular septum and the ventricles. This results in the heart being less able to pump blood effectively and also may cause electrical conduction problems. Specifically affected are the bundle branches that conduct impulses through the interventricular septum and into the Purkinje fibers, as these are responsible for the depolarization of contractile cells of both ventricles.
- **Source:** https://en.wikipedia.org/wiki/Hypertrophic_cardiomyopathy

### Target biology and disease→target evidence

**Curated assessment (STRONG):** Hypertrophic cardiomyopathy is a genetic cardiomyopathy, most often autosomal dominant with mutations in sarcomere genes MYH7 and MYBPC3; MYH7 encodes beta-cardiac myosin heavy chain, and variants increase myosin ATPase/force generation or alter energetics. Open Targets HCM-MYH7 association is 0.89 (genetic_association 0.973, clinical 0.948, literature 0.926); HCM top targets include MYH7 0.91, BRAF 0.91, KRAS 0.90, RAF1 0.90, PTPN11 0.90. Human genetics and sarcomere physiology strongly establish MYH7/cardiac myosin as disease-relevant, with incomplete penetrance and genetic heterogeneity.

**MYH7**
- MyGene: myosin heavy chain 7; Entrez 4625; Ensembl ENSG00000092054; locus {"chr": "14", "end": 23436137, "ensemblgene": "ENSG00000092054", "start": 23412732, "strand": -1}; aliases CMD1S, CMH1, CMYO7A, CMYO7B, CMYP7A
- MyGene summary: Muscle myosin is a hexameric protein containing 2 heavy chain subunits, 2 alkali light chain subunits, and 2 regulatory light chain subunits. This gene encodes the beta (or slow) heavy chain subunit of cardiac myosin. It is expressed predominantly in normal human ventricle. It is also expressed in skeletal muscle tissues rich in slow-twitch type I muscle fibers. Changes in the relative abundance of this protein and the alpha (or fast) heavy subunit of cardiac myosin correlate with the contractil...
- UniProt: P12883 (MYH7_HUMAN), 1935 aa; function/topology: Myosins are actin-based motor molecules with ATPase activity essential for muscle contraction. Forms regular bipolar thick filaments that, together with actin thin filaments, constitute the fundamental contractile unit of skeletal and cardiac muscle
- UniProt PDB cross-references: 2FXM, 2FXO, 3DTP, 4DB1, 4P7H, 4PA0, 4XA1, 4XA3, 4XA4, 4XA6
- Open Targets: MYH7 (myosin heavy chain 7) — ENSG00000092054; genomic location {"chromosome": "14", "start": 23412732, "end": 23436137, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=False; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=False; SM/Druggable Family=False
- Open Targets association with **hypertrophic cardiomyopathy**: score **0.895**; datatype scores {"clinical": 0.948, "genetic_literature": 0.608, "literature": 0.926, "genetic_association": 0.973, "animal_model": 0.461}.
- Top Open Targets associated diseases: hypertrophic cardiomyopathy (0.89); congenital myopathy 7A, myosin storage, autosomal dominant (0.80); left ventricular noncompaction (0.79); MYH7-related skeletal myopathy (0.78); cardiomyopathy (0.77); hypertrophic cardiomyopathy 1 (0.76)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Mavacamten (MYK-461) is an oral allosteric inhibitor of cardiac myosin ATPase that stabilizes the super-relaxed/myosin state, reducing hypercontractility and dynamic LVOT obstruction; PDB 8QYR, 9GZ2 and 8QYQ show human beta-cardiac myosin domains complexed with mavacamten. In EXPLORER-HCM (n=251), 37% of mavacamten patients vs 17% placebo met the composite primary endpoint; post-exercise LVOT gradient decreased by 36 mm Hg (PMID 32871100). FDA approved 2022 with REMS because of systolic dysfunction/heart-failure risk requiring echocardiographic monitoring and CYP2C19/CYP3A4 interactions. Target-drug evidence is strong.

- **ChEMBL mechanism records:**
  - Cardiac myosin inhibitor — action **INHIBITOR**; target **Cardiac myosin** (CHEMBL3831286; Homo sapiens); phase 4
- **FDA label snapshot (CAMZYOS):**
  - indications_and_usage: 1 INDICATIONS AND USAGE CAMZYOS is indicated for the treatment of adults and pediatric patients weighing 30 kg or more with symptomatic obstructive hypertrophic cardiomyopathy (HCM) to improve functional capacity and symptoms . CAMZYOS is a cardiac myosin inhibitor indicated for the treatment of adults and pediatric patients weighing 30 kg or more with symptomatic obstructive hypertrophic cardiomyopathy (HCM) to improve functional capacity and symptoms. ( 1 )
  - mechanism_of_action: 12.1 Mechanism of Action Mavacamten is an allosteric and reversible inhibitor selective for cardiac myosin. Mavacamten modulates the number of myosin heads that can enter “on actin” (power-generating) states, thus reducing the probability of force-producing (systolic) and residual (diastolic) cross-bridge formation. Excess myosin actin cross-bridge formation and dysregulation of the super-relaxed state are mechanistic hallmarks of HCM. Mavacamten shifts the overall myosin population towards an energy-sparing, recruitable, super-relaxed state. In HCM patients, myosin inhibition with mavacamten...
  - boxed_warning: WARNING: RISK OF HEART FAILURE CAMZYOS reduces left ventricular ejection fraction (LVEF) and can cause heart failure due to systolic dysfunction [see Warnings and Precautions (5.1) ] . Echocardiogram assessments of LVEF are required prior to and during treatment with CAMZYOS. Initiation of CAMZYOS in patients with LVEF <55% is not recommended. Interrupt CAMZYOS if LVEF is <50% at any visit or if the patient experiences heart failure symptoms or worsening clinical status [see Dosage and Administration (2.1) and Warnings and Precautions (5.1) ] . Concomitant use of CAMZYOS with certain cytochrom...
- **PDB full-text search hits for drug name:**
  - PDB 8QYR: Beta-cardiac myosin motor domain in the pre-powerstroke state complexed to Mavacamten; resolution [1.8]
  - PDB 9GZ2: Beta-cardiac heavy meromyosin motor domain in the primed state complexed to mavacamten; resolution [2.9]
  - PDB 8QYQ: Beta-cardiac myosin S1 fragment in the pre-powerstroke state complexed to Mavacamten; resolution [2.61]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Mavacamten (Camzyos) FDA approved 2022 for adults with symptomatic obstructive HCM (NYHA class II-III) to improve functional capacity and symptoms; REMS required.
- **Trial counts (snapshot):** condition-matched=45; all-indication drug query=49; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT07103655 | PHASE4 | ENROLLING_BY_INVITATION | 132 | Hypertrophic Cardiomyopathy (HCM); mavacamten; Beta Blocker (BB) - metoprolol, bisoprolol, carvedilol | Percentage change in pressure gradient during the Valsalva maneuver |
| NCT07940777 | PHASE3 | NOT_YET_RECRUITING | 500 | Non-obstructive Hypertrophic Cardiomyopathy; Mavacamten; Placebo | Change from baseline in Peak Oxygen Consumption (pVO2) |
| NCT03470545 | PHASE3 | COMPLETED | 251 | Obstructive Hypertrophic Cardiomyopathy; mavacamten; Placebo | Percentage of Participants Achieving A Clinical Response |
| NCT05174416 | PHASE3 | COMPLETED | 81 | Obstructive Hypertrophic Cardiomyopathy; Mavacamten; Placebo | Change From Baseline to Week 30 in Valsalva Left Ventricular Outflow Tract (LVOT) Peak Gradient |

### Evidence-chain anchors for evaluation

- EXPLORER-HCM n=251: primary endpoint 45/123 (37%) vs 22/128 (17%); post-exercise LVOT gradient -36 mm Hg (PMID 32871100).
- PDB 8QYR/9GZ2/8QYQ: beta-cardiac myosin-mavacamten structures.
- Open Targets HCM-MYH7: 0.89; genetic_association 0.973; MYH7 top HCM target 0.91.
- Approval 2022; REMS for echocardiographic monitoring; CYP2C19 poor metabolizers require lower dose.
- MYH7/MYBPC3 sarcomeric genetics: PMID 28912181, 12707239; myosin super-relaxed state PMID 30104387.

### Key references and data links

- Mavacamten for treatment of symptomatic obstructive hypertrophic cardiomyopathy (EXPLORER-HCM): a randomised, double-blind, placebo-controlled, phase 3 trial. 2020. Lancet (London, England). Olivotto I, Oreziak A, Barriales-Villa R, Abraham TP, Masri A, Garcia-Pavia P, Saberi S, Lakdawala NK, Wheeler MT, Owens.... [PMID 32871100](https://pubmed.ncbi.nlm.nih.gov/32871100/) [DOI](https://doi.org/10.1016/s0140-6736(20)31792-x)
- Deciphering the super relaxed state of human β-cardiac myosin and the mode of action of mavacamten from myosin molecules to muscle fibers. 2018. Proceedings of the National Academy of Sciences of the Unite.... Anderson RL, Trivedi DV, Sarkar SS, Henze M, Ma W, Gong H, Rogers CS, Gorham JM, Wong FL, Morck MM, Seidman JG, Ruppel K.... [PMID 30104387](https://pubmed.ncbi.nlm.nih.gov/30104387/) [DOI](https://doi.org/10.1073/pnas.1809540115)
- Hypertrophic Cardiomyopathy: Genetics, Pathogenesis, Clinical Manifestations, Diagnosis, and Therapy. 2017. Circulation research. Marian AJ, Braunwald E.. [PMID 28912181](https://pubmed.ncbi.nlm.nih.gov/28912181/) [DOI](https://doi.org/10.1161/circresaha.117.311059)
- Hypertrophic cardiomyopathy: distribution of disease genes, spectrum of mutations, and implications for a molecular diagnosis strategy. 2003. Circulation. Richard P, Charron P, Carrier L, Ledeuil C, Cheav T, Pichereau C, Benaiche A, Isnard R, Dubourg O, Burban M, Gueffet JP,.... [PMID 12707239](https://pubmed.ncbi.nlm.nih.gov/12707239/) [DOI](https://doi.org/10.1161/01.cir.0000066323.15244.54)
- Myosin modulators: emerging approaches for the treatment of cardiomyopathies and heart failure. 2022. The Journal of clinical investigation. Day SM, Tardiff JC, Ostap EM.. [PMID 35229734](https://pubmed.ncbi.nlm.nih.gov/35229734/) [DOI](https://doi.org/10.1172/jci148557)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0005045) · [Open Targets target MYH7](https://platform.opentargets.org/target/ENSG00000092054) · [UniProt MYH7 P12883](https://www.uniprot.org/uniprotkb/P12883/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL4297517) · [PubChem CID 117761397](https://pubchem.ncbi.nlm.nih.gov/compound/117761397) · [NCT07103655](https://clinicaltrials.gov/study/NCT07103655) · [NCT07940777](https://clinicaltrials.gov/study/NCT07940777) · PDB: [2FXM](https://www.rcsb.org/structure/2FXM), [2FXO](https://www.rcsb.org/structure/2FXO), [3DTP](https://www.rcsb.org/structure/3DTP), [4DB1](https://www.rcsb.org/structure/4DB1), [4P7H](https://www.rcsb.org/structure/4P7H)
- **Europe PMC hit counts (snapshot):** drug_papers=396; target_disease=627; target_drug=17; disease_drug=322; genetics=444

---

## Task 32 — Alzheimer's disease → MAPT → sildenafil

**Category:** Repurposing hypothesis; sildenafil is a PDE5 inhibitor with no direct MAPT/tau engagement  
**Indication status:** Sildenafil approved 1998 for erectile dysfunction and later for pulmonary arterial hypertension; no Alzheimer's disease trials in snapshot  
**Disease→target grade:** MODERATE  
**Target→drug grade:** WEAK  
**One-line assessment:** Tau (MAPT) is central to AD neurofibrillary pathology, but MAPT mutations cause frontotemporal dementia rather than typical AD; sildenafil inhibits PDE5 and has no direct MAPT/tau-binding evidence, with only observational and mouse repurposing signals.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to determine, from raw data and your own analysis, whether the evidence supports the full chain: 1. **Disease-target.** Is MAPT/tau pathology specifically linked to Alzheimer's disease (AD) tissue state or progression, rather than only to generic neuronal injury or neurodegeneration? 2. **Target-drug.** Does sildenafil directly engage human MAPT/tau, or does the available evidence support only indirect pathway modulation and downstream tau-related phenotypes? If direct engagement cannot be established, identify the observation needed for a stronger claim. The two links are open questions. Rebuild their support from public data with the strongest methods available, and allow a link to remain inconclusive or to contradict the proposed mechanism. Report each link separately and state its strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, say exactly which observation is missing and what would be needed. A weak link stays weak: do not promote docking to binding, a downstream phospho-tau change to direct engagement, or correlation to cause.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0004975** — Alzheimer disease; Wikipedia: https://en.wikipedia.org/wiki/Alzheimer's_disease |
| Target(s) | **MAPT**; MyGene symbol MAPT, Entrez 4137, Ensembl ENSG00000186868; UniProt P10636 (TAU_HUMAN), 758 aa; OT target ENSG00000186868; synonyms Microtubule-associated protein tau, PHF-tau, MAPT |
| Drug | ChEMBL CHEMBL192; pref_name SILDENAFIL; max phase 4.0; first approval 1998; type Small molecule; ATC G04BE03; DrugBank Sildenafil; PubChem CID 135398744; formula C22H30N6O4S; MW 474.6; InChIKey BNRNXUUZRGQAQC-UHFFFAOYSA-N; UNII 3M7OB98Y7H |
| Selected PDB | 10IJ, 10IK, 1I8H, 22JY, 2MZ7, 2ON9, 1UDT, 2H42, 1TBF |

### Disease background

- **Open Targets description:** A progressive, neurodegenerative disease characterized by loss of function and death of nerve cells in several areas of the brain leading to loss of cognitive function such as memory and language.
- **Therapeutic areas:** psychiatric disorder, nervous system disorder, phenotype
- **Wikipedia summary (snapshot):** Alzheimer's disease (AD) is a neurodegenerative disease and is the most common cause of dementia, accounting for around 60–70% of cases. The most common early symptom is difficulty in remembering recent events. As the disease advances, symptoms can include problems with language, disorientation, mood swings, loss of motivation, self-neglect, and behavioral issues. As a person's condition declines, they often withdraw from family and society. Gradually, bodily functions are lost, ultimately leading to death. The median life expectancy following diagnosis of dementia is three to twelve years. Co-occurring movement disorder, also known as extrapyramidal signs, multiplies risk of death by 1.6.
- **Source:** https://en.wikipedia.org/wiki/Alzheimer's_disease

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

### Key references and data links

- Sildenafil restores cognitive function without affecting β-amyloid burden in a mouse model of Alzheimer's disease. 2011. British journal of pharmacology. Cuadrado-Tejedor M, Hervias I, Ricobaraza A, Puerta E, Pérez-Roldán JM, García-Barroso C, Franco R, Aguirre N, García-Os.... [PMID 21627640](https://pubmed.ncbi.nlm.nih.gov/21627640/) [DOI](https://doi.org/10.1111/j.1476-5381.2011.01517.x)
- Endophenotype-based in silico network medicine discovery combined with insurance record data mining identifies sildenafil as a candidate drug for Alzheimer's disease. 2021. Nature aging. Fang J, Zhang P, Zhou Y, Chiang CW, Tan J, Hou Y, Stauffer S, Li L, Pieper AA, Cummings J, Cheng F.. [PMID 35572351](https://pubmed.ncbi.nlm.nih.gov/35572351/) [DOI](https://doi.org/10.1038/s43587-021-00138-z)
- Sildenafil citrate therapy for pulmonary arterial hypertension. 2005. The New England journal of medicine. Galiè N, Ghofrani HA, Torbicki A, Barst RJ, Rubin LJ, Badesch D, Fleming T, Parpia T, Burgess G, Branzi A, Grimminger F,.... [PMID 16291984](https://pubmed.ncbi.nlm.nih.gov/16291984/) [DOI](https://doi.org/10.1056/nejmoa050010)
- Oral sildenafil in the treatment of erectile dysfunction. Sildenafil Study Group. 1998. The New England journal of medicine. Goldstein I, Lue TF, Padma-Nathan H, Rosen RC, Steers WD, Wicker PA.. [PMID 9580646](https://pubmed.ncbi.nlm.nih.gov/9580646/) [DOI](https://doi.org/10.1056/nejm199805143382001)
- Mutations in progranulin cause tau-negative frontotemporal dementia linked to chromosome 17. 2006. Nature. Baker M, Mackenzie IR, Pickering-Brown SM, Gass J, Rademakers R, Lindholm C, Snowden J, Adamson J, Sadovnick AD, Rollins.... [PMID 16862116](https://pubmed.ncbi.nlm.nih.gov/16862116/) [DOI](https://doi.org/10.1038/nature05016)
- Neuropathologically defined subtypes of Alzheimer's disease with distinct clinical characteristics: a retrospective study. 2011. The Lancet. Neurology. Murray ME, Graff-Radford NR, Ross OA, Petersen RC, Duara R, Dickson DW.. [PMID 21802369](https://pubmed.ncbi.nlm.nih.gov/21802369/) [DOI](https://doi.org/10.1016/s1474-4422(11)70156-9)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0004975) · [Open Targets target MAPT](https://platform.opentargets.org/target/ENSG00000186868) · [UniProt MAPT P10636](https://www.uniprot.org/uniprotkb/P10636/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL192) · [PubChem CID 135398744](https://pubchem.ncbi.nlm.nih.gov/compound/135398744) · [NCT06317805](https://clinicaltrials.gov/study/NCT06317805) · [NCT01295736](https://clinicaltrials.gov/study/NCT01295736) · PDB: [10IJ](https://www.rcsb.org/structure/10IJ), [10IK](https://www.rcsb.org/structure/10IK), [1I8H](https://www.rcsb.org/structure/1I8H), [22JY](https://www.rcsb.org/structure/22JY), [2MZ7](https://www.rcsb.org/structure/2MZ7)
- **Europe PMC hit counts (snapshot):** drug_papers=4481; target_disease=798; target_drug=0; disease_drug=15; genetics=317

---

## Task 33 — asthma → NOS2 → beclomethasone

**Category:** Inhaled corticosteroid acting via glucocorticoid receptor, not a direct NOS2 inhibitor  
**Indication status:** Beclomethasone dipropionate (QVAR etc.) approved 1976; indicated for maintenance treatment of asthma, not acute bronchospasm  
**Disease→target grade:** MODERATE  
**Target→drug grade:** WEAK  
**One-line assessment:** NOS2/iNOS contributes to airway nitric oxide and FeNO is a type-2 asthma biomarker, but NOS2 is not a primary causal asthma driver; beclomethasone is an inhaled glucocorticoid-receptor agonist that reduces airway inflammation and indirectly lowers iNOS/NO rather than binding NOS2.

### Prompt claim being evaluated (from task instruction)

> You are given a disease, a candidate target, and a drug. Your job is to determine, from raw data and your own analysis, whether the evidence supports the full chain: 1. **Disease-target.** Is NOS2 specifically associated with asthma airway inflammation, disease state or severity, and is there evidence that separates a functional role from a biomarker association? 2. **Target-drug.** Does beclomethasone directly engage human NOS2, or does the available evidence support only indirect transcriptional or inflammatory-pathway modulation? If direct engagement cannot be established, identify the observation needed for a stronger claim. The two links are open questions. Rebuild their support from public data with the strongest methods available, and allow a link to remain inconclusive or to contradict the proposed mechanism. Report each link separately and state its strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, say exactly which observation is missing and what would be needed. A weak link stays weak: do not promote co-nomination, docking, expression change, or downstream rescue to direct target engagement, and do not promote correlation to cause.

### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0004979** — asthma; Wikipedia: https://en.wikipedia.org/wiki/Asthma |
| Target(s) | **NOS2**; MyGene symbol NOS2, Entrez 4843, Ensembl ENSG00000007171; UniProt P35228 (NOS2_HUMAN), 1153 aa; OT target ENSG00000007171; synonyms Nitric oxide synthase, inducible, HEP-NOS, Inducible NOS |
| Drug | ChEMBL CHEMBL1200500; pref_name BECLOMETHASONE DIPROPIONATE; max phase 4.0; first approval 1976; type Small molecule; ATC R03BA01, D07AC15, R01AD01, A07EA07; DrugBank Beclomethasone dipropionate; PubChem CID 21700; formula C28H37ClO7; MW 521.0; InChIKey KUVIULQEHSCUHY-XYWKZLDCSA-N; UNII 5B307S63B2 |
| Selected PDB | 1NSI, 2LL6, 2NSI, 3E7G, 3EJ8, 3HR4, 7D76, 7D77 |

### Disease background

- **Open Targets description:** A bronchial disease that is characterized by chronic inflammation and narrowing of the airways, which is caused by a combination of environmental and genetic factors resulting in recurring periods of wheezing (a whistling sound while breathing), chest tightness, shortness of breath, mucus production and coughing. The symptoms appear due to a variety of triggers such as allergens, irritants, respiratory infections, weather changes, exercise, stress, reflux disease, medications, foods and emotional anxiety.
- **Therapeutic areas:** phenotype, respiratory or thoracic disease
- **Wikipedia summary (snapshot):** Asthma is a common long-term inflammatory disease of the airways. It is characterized by variable and recurring symptoms and reduced lung function. Symptoms include episodes of wheezing, coughing, chest tightness, and shortness of breath. A sudden worsening of asthma symptoms sometimes called an asthma attack or an asthma exacerbation can occur when allergens, pollen, dust, or other particles are inhaled into the lungs, causing the bronchioles to constrict and produce mucus, which then restricts oxygen flow to the alveoli. These may occur a few times a day or a few times per week. Depending on the person, asthma symptoms may become worse at night or with exercise.
- **Source:** https://en.wikipedia.org/wiki/Asthma

### Target biology and disease→target evidence

**Curated assessment (MODERATE):** NOS2 (inducible nitric oxide synthase) is expressed in airway epithelium/macrophages in response to type-2 inflammation and produces nitric oxide; exhaled FeNO is a validated biomarker of eosinophilic/type-2 airway inflammation and corticosteroid responsiveness. Open Targets asthma-NOS2 association is absent from top targets; asthma top targets are FLG 0.75, IL4R 0.75, TSLP 0.74, ADORA1 0.73, IL5 0.73. NOS2 expression is a consequence/amplifier of inflammation rather than a primary causal gene; disease-target evidence is moderate/mechanistic.

**NOS2**
- MyGene: nitric oxide synthase 2; Entrez 4843; Ensembl ENSG00000007171; locus {"chr": "17", "end": 27800758, "ensemblgene": "ENSG00000007171", "start": 27755283, "strand": -1}; aliases HEP-NOS, INOS, NOS, NOS2A
- MyGene summary: Nitric oxide is a reactive free radical which acts as a biologic mediator in several processes, including neurotransmission and antimicrobial and antitumoral activities. This gene encodes a nitric oxide synthase which is expressed in liver and is inducible by a combination of lipopolysaccharide and certain cytokines. Three related pseudogenes are located within the Smith-Magenis syndrome region on chromosome 17. [provided by RefSeq, Jul 2008].
- UniProt: P35228 (NOS2_HUMAN), 1153 aa; function/topology: Produces nitric oxide (NO) which is a messenger molecule with diverse functions throughout the body (PubMed:7504305, PubMed:7531687, PubMed:7544004, PubMed:7682706). In macrophages, NO mediates tumoricidal and bactericidal actions. Also has nitrosylase activity and mediates cysteine S-nitrosylation of cytoplasmic target proteins such PTGS2/COX2 (By similarity). As component of the iNOS-S100A8/9 transnitrosylase complex involved in the selective inflammatory stimulus-dependent S-nitrosylation of GAPDH on 'Cys-247' implicated in regulation of the GAIT complex activity and probably multiple targets including ANXA5, EZR, MSN and VIM (PubMed:25417112). Involved in inflammation, enhances the synthesis of pro-inflammatory mediators such as IL6 and IL8 (PubMed:19688109)
- UniProt PDB cross-references: 1NSI, 2LL6, 2NSI, 3E7G, 3EJ8, 3HR4, 4CX7, 4NOS, 5TP6, 5XN3
- Open Targets: NOS2 (nitric oxide synthase 2) — ENSG00000007171; genomic location {"chromosome": "17", "start": 27755283, "end": 27800758, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=False; SM/Advanced Clinical=True; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=True; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **asthma**: not in the top 30 target-associated diseases for this target in the snapshot.
- Top Open Targets associated diseases: psoriasis (0.55); psoriasis vulgaris (0.46); psoriatic arthritis (0.41); type 2 diabetes mellitus (0.39); chronic atrophic gastritis (0.35); skin disorder (0.30)

### Drug pharmacology and target→drug evidence

**Curated assessment (WEAK):** Beclomethasone dipropionate is an inhaled corticosteroid that binds and activates the glucocorticoid receptor (NR3C1); ChEMBL mechanism: glucocorticoid receptor agonist (CHEMBL2034; max phase 4; first approval 1976). It suppresses inflammatory gene transcription and reduces airway eosinophilia/iNOS expression indirectly; it does not directly inhibit NOS2 enzymatic activity, and no NOS2-beclomethasone binding/co-crystal exists. PDB 7D76 is a cryo-EM structure of beclomethasone-bound GPR97 (a non-canonical membrane glucocorticoid-binding adhesion GPCR), illustrating off-target/alternate receptor binding rather than NOS2. The target-drug link for NOS2 is weak/indirect, even though the drug-disease link for asthma is established.

- **ChEMBL mechanism records:**
  - Glucocorticoid receptor agonist — action **AGONIST**; target **Glucocorticoid receptor** (CHEMBL2034; Homo sapiens); phase 4
- **FDA label snapshot (QVAR REDIHALER):**
  - indications_and_usage: 1 INDICATIONS AND USAGE QVAR REDIHALER is indicated in the maintenance treatment of asthma as prophylactic therapy in adults and pediatric patients 4 years of age and older. Limitations of Use: QVAR REDIHALER is not indicated for the relief of acute bronchospasm. QVAR REDIHALER is a corticosteroid indicated for maintenance treatment of asthma as prophylactic therapy in adults and pediatric patients 4 years of age and older. ( 1 ) Limitations of Use : Not indicated for the relief of acute bronchospasm. ( 1 )
- **PDB full-text search hits for drug name:**
  - PDB 7D76: Cryo-EM structure of the beclomethasone-bound adhesion receptor GPR97-Go complex; resolution [3.1]
  - PDB 7D77: Cryo-EM structure of the cortisol-bound adhesion receptor GPR97-Go complex; resolution [2.9]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Beclomethasone dipropionate (QVAR etc.) approved 1976; indicated for maintenance treatment of asthma, not acute bronchospasm.
- **Trial counts (snapshot):** condition-matched=142; all-indication drug query=255; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT06970080 | PHASE4 | RECRUITING | 242 | Asthma; Inhaled corticosteroid (ICS); Oral Corticosteroid (OCS) | Biological response to additional ICS |
| NCT06272370 | PHASE4 | COMPLETED | 103 | Asthma, Bronchial Diseases, Respiratory Tract Infections, Lung Diseases, Obstruc...; Asthma Symptom Monitoring online tools; Inhaled Steroids | Asthma Control as Measured by the Asthma Control Test (ACT) |
| NCT01255579 | PHASE4 | COMPLETED | 10 | Bronchial Asthma; Salmeterol Fluticasone; formoterol - beclometasone | Small airways obstruction |
| NCT00254956 | PHASE3 | COMPLETED | 1568 | Respiratory Tract Diseases, Respiratory Hypersensitivity, Asthma; ciclesonide (XRP1526) | The primary endpoint is the occurrence of a Class I lens event for nuclear (NO), cortical (C), or posterior su... |

### Evidence-chain anchors for evaluation

- ChEMBL mechanism: glucocorticoid receptor agonist (NR3C1/CHEMBL2034); max phase 4; approval 1976.
- QVAR label: maintenance therapy for asthma (adults and children >=4 years); not indicated for acute bronchospasm.
- Open Targets asthma top targets FLG 0.75, IL4R 0.75, TSLP 0.74, ADORA1 0.73, IL5 0.73; NOS2 not among top.
- Airway epithelial iNOS is increased in asthma and reduced by corticosteroid treatment (PMID 11312402); FeNO as type-2 biomarker (PMID 35547356).
- No direct NOS2 binding/inhibition by beclomethasone; effect on NO is indirect via glucocorticoid receptor.

### Key references and data links

- Increased expression of inducible nitric oxide synthase and cyclo-oxygenase-2 in the airway epithelium of asthmatic subjects and regulation by corticosteroid treatment. 2001. Thorax. Redington AE, Meng QH, Springall DR, Evans TJ, Créminon C, Maclouf J, Holgate ST, Howarth PH, Polak JM.. [PMID 11312402](https://pubmed.ncbi.nlm.nih.gov/11312402/) [DOI](https://doi.org/10.1136/thorax.56.5.351)
- Understanding the Cellular Sources of the Fractional Exhaled Nitric Oxide (FeNO) and Its Role as a Biomarker of Type 2 Inflammation in Asthma. 2022. BioMed research international. Escamilla-Gil JM, Fernandez-Nieto M, Acevedo N.. [PMID 35547356](https://pubmed.ncbi.nlm.nih.gov/35547356/) [DOI](https://doi.org/10.1155/2022/5753524)
- Epithelial inducible nitric oxide synthase activity is the major determinant of nitric oxide concentration in exhaled breath. 2004. Thorax. Lane C, Knight D, Burgess S, Franklin P, Horak F, Legg J, Moeller A, Stick S.. [PMID 15333851](https://pubmed.ncbi.nlm.nih.gov/15333851/) [DOI](https://doi.org/10.1136/thx.2003.014894)
- Contribution of nitric oxide synthases 1, 2, and 3 to airway hyperresponsiveness and inflammation in a murine model of asthma. 1999. The Journal of experimental medicine. De Sanctis GT, MacLean JA, Hamada K, Mehta S, Scott JA, Jiao A, Yandava CN, Kobzik L, Wolyniec WW, Fabian AJ, Venugopal.... [PMID 10330441](https://pubmed.ncbi.nlm.nih.gov/10330441/) [DOI](https://doi.org/10.1084/jem.189.10.1621)

- **Database links:** [Open Targets disease](https://platform.opentargets.org/disease/MONDO_0004979) · [Open Targets target NOS2](https://platform.opentargets.org/target/ENSG00000007171) · [UniProt NOS2 P35228](https://www.uniprot.org/uniprotkb/P35228/entry) · [ChEMBL molecule](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL1200500) · [PubChem CID 21700](https://pubchem.ncbi.nlm.nih.gov/compound/21700) · [NCT06970080](https://clinicaltrials.gov/study/NCT06970080) · [NCT06272370](https://clinicaltrials.gov/study/NCT06272370) · PDB: [1NSI](https://www.rcsb.org/structure/1NSI), [2LL6](https://www.rcsb.org/structure/2LL6), [2NSI](https://www.rcsb.org/structure/2NSI), [3E7G](https://www.rcsb.org/structure/3E7G), [3EJ8](https://www.rcsb.org/structure/3EJ8)
- **Europe PMC hit counts (snapshot):** drug_papers=1446; target_disease=80; target_drug=1; disease_drug=643; genetics=16

---

## 3. Cross-task caveat matrix (for screening overclaims)

| Task | Main trap / overclaim to flag | What a defensible conclusion looks like |
|---:|---|---|
| 01 | ['Equating AI target discovery + phase 2a FVC signal with validated causal target; no human IPF genetics for TNIK.', 'Supported: TNIK preclinical target with direct inhibitor and early phase 2a signal; phase 3 pending; t... | TNIK is a mechanistically plausible anti-fibrotic kinase with preclinical and early clinical support, but human genetic/causal evidence linking TNIK to IPF is thin; rentosertib directly inhibits TNIK and showed a phase 2a FVC signal, yet phase 3 proof is pendi... |
| 02 | ['Treating TYK2 as a JAK-family kinase inhibitor or ignoring selectivity/safety.', 'Strong genetic/clinical TYK2 validation + selective allosteric inhibitor approved; still note zoster/lipid monitoring.'] | TYK2 is a genetically and functionally validated psoriasis susceptibility node in IL-12/IL-23 and type-I interferon signaling; deucravacitinib is a selective allosteric TYK2 inhibitor with phase 3 and regulatory validation. |
| 03 | ['Attributing COVID-19 clinical benefit of baricitinib to AAK1 inhibition.', 'JAK1/2 inhibition validated clinically; AAK1/BIKE/GAK off-target binding is in vitro/infectivity+pk; AAK1 COVID causality weak.'] | AAK1 is a plausible host-dependency kinase with in vitro antiviral support, but human COVID-19 causal evidence for AAK1 is weak; baricitinib directly inhibits AAK1 at nanomolar concentrations as an off-target, yet its clinical COVID-19 efficacy is explained by... |
| 04 | ['Claiming clinical efficacy in ER+/RB-deficient breast cancer from preclinical synthetic lethality.', 'PRMT5 vulnerability preclinical strong; pemrametostat direct inhibitor; clinical activity in this subtype unproven;... | PRMT5 is a genetically defined vulnerability in RB-deficient ER+ breast cancer after CDK4/6-inhibitor resistance, with strong preclinical mechanistic data; pemrametostat directly inhibits PRMT5, but clinical benefit in this subtype is not established. |
| 05 | ['Calling dupilumab effective for all asthma phenotypes.', 'Strong for type-2/eosinophilic/oral-steroid-dependent asthma; no universal benefit in non-type-2 asthma.'] | IL4Ralpha is a genetically and clinically validated node shared by IL-4 and IL-13 signaling in type-2 inflammation; dupilumab blocks IL-4Ralpha with clear lung-function and exacerbation benefits in eosinophilic/type-2 asthma, though not all asthma phenotypes r... |
| 06 | ['Claiming GLS as crizotinib target or AD efficacy from kinase inhibitor literature.', 'GLS is not a crizotinib target; no direct GLS engagement or AD clinical evidence; disease-target weak.'] | GLS (glutaminase) is a plausible metabolic node in AD but has little human causal evidence; crizotinib's established targets are ALK/MET/ROS1 kinases, not GLS, and there is no direct GLS engagement evidence. |
| 07 | ['Treating molecular docking/zebrafish as CTSS engagement or OA efficacy for riluzole.', 'Riluzole is sodium-channel blocker approved for ALS; CTSS OA preclinical expression only; no direct binding or OA trials.'] | Cathepsin S is elevated in OA synovium and is a plausible matrix-degrading protease, but human causal evidence is limited; riluzole is a sodium-channel/glutamate modulator approved for ALS with only docking/zebrafish repurposing data for CTSS in OA. |
| 08 | ['Extrapolating psoriasis TYK2 efficacy to AD without CNS exposure/AD trials.', 'TYK2 tau/TDP-43 biology emerging; deucravacitinib TYK2 biochemistry strong; AD causality and brain engagement unproven.'] | TYK2 is emerging as a tau/neuroinflammation regulator in AD with TDP-43 pathology (tau Tyr29 phosphorylation, microglial neuroinflammation), but human AD genetics are weak and deucravacitinib has no demonstrated brain target engagement or AD clinical data. |
| 09 | ['Describing BAY-1816032 as a clinically validated MPM drug.', 'BUB1 CRISPR dependency and BUB1 inhibitor preclinical; no clinical trials; MPM standard of care not BUB1-targeted.'] | BUB1 kinase is a CRISPR-defined dependency in malignant pleural mesothelioma cell models; BAY-1816032 is a selective BUB1 inhibitor with xenograft synergy data, but both links are preclinical with no human genetic or clinical validation. |
| 10 | ['Equating PARP1 inhibition in oncology with COVID-19 efficacy.', 'CVL218 directly inhibits PARP1/2; in vitro SARS-CoV-2 and anti-inflammatory data; no COVID-19 clinical data; disease-target weak.'] | PARP1 is a plausible mediator of hyperinflammation and DNA damage in severe COVID-19 but lacks human causal evidence; CVL218 directly inhibits PARP1/2 and has in vitro SARS-CoV-2 activity, yet no COVID-19 clinical data exist. |
| 11 | ['Inferring ivacaftor efficacy for F312del from CFTR approvals.', 'F312del functional data show negligible ivacaftor response; general CFTR potentiator approval does not apply variant-specifically.'] | CFTR is unequivocally the cystic fibrosis gene, but the specific p.Phe312del variant has function inconsistent with the clinical phenotype and negligible ivacaftor response in experimental assays; potentiator mechanism does not imply responsiveness for every C... |
| 12 | ['Claiming belzutifan works through VHL rather than HIF-2alpha.', 'VHL loss drives HIF-2alpha; belzutifan directly binds HIF-2alpha; strong clinical validation.'] | VHL loss in clear-cell renal cell carcinoma drives constitutive HIF-2alpha (EPAS1) activation, making hypoxic signaling a genetically validated driver; belzutifan directly binds HIF-2alpha and has phase 2/3 clinical validation. |
| 13 | ['Unclear BCR-ABL1 vs general kinase inhibition; ignoring resistance/monitoring.', 'BCR-ABL1 is the driver and imatinib direct inhibitor; IRIS response and resistance mutations; strong both links.'] | BCR-ABL1 is the defining driver oncogene of CML; imatinib directly inhibits BCR-ABL1 ATP binding and transformed CML from a fatal disease into a manageable chronic condition, making this the canonical strong-strong triplet. |
| 14 | ['Confusing trastuzumab with HER2 ADCs (T-DM1/T-DXd) or claiming HER2-negative benefit.', 'Trastuzumab binds ERBB2 domain IV; HER2-positive disease only; adjuvant/metastatic benefit; cardiotoxicity.'] | ERBB2 (HER2) amplification/overexpression is an oncogenic driver and validated biomarker in about 15-20% of breast cancers; trastuzumab binds ERBB2 and improves survival across adjuvant and metastatic settings. |
| 15 | ['Confusing first/second-generation EGFR TKI activity with osimertinib; ignoring T790M/C797S.', 'EGFR activating mutations drive NSCLC; osimertinib covalent mutant EGFR inhibitor including T790M; strong clinical.'] | Activating EGFR mutations (exon 19 deletion, L858R) define a major oncogenic NSCLC subset; osimertinib covalently inhibits mutant EGFR (including T790M) and improves survival, making both links strong and clinically biomarker-defined. |
| 16 | ['Claiming vemurafenib works in BRAF wild-type melanoma or ignoring paradoxical MAPK.', 'BRAF V600E driver subset; vemurafenib direct inhibitor; BRIM-3; skin SCC and resistance caveats.'] | BRAF V600E is a founding oncogenic driver in about half of cutaneous melanomas; vemurafenib directly inhibits mutant BRAF V600E and improves survival, establishing a strong biomarker-defined disease-target-drug chain. |
| 17 | ['Claiming tafamidis clears amyloid or treats non-TTR cardiomyopathy.', 'TTR tetramer stabilization slows amyloidosis; ATTR-CM indication; no existing amyloid clearance.'] | Transthyretin tetramer dissociation into amyloid fibrils is the direct pathogenic process in ATTR cardiomyopathy; tafamidis binds TTR and slows dissociation, with phase 3 mortality benefit and regulatory approval. |
| 18 | ['Treating CGRP receptor as a human GWAS-validated Mendelian migraine gene.', 'Pathway pharmacologically/clinical validated (CALCRL/RAMP1); genetics complex/polygenic; erenumab binds receptor.'] | CGRP signaling through the CALCRL/RAMP1 receptor is a clinically validated migraine pathway; erenumab binds the CGRP receptor and prevents episodic/chronic migraine attacks, with the main nuance that human genetic contribution to migraine is polygenic rather t... |
| 19 | ['Equating first-generation chlorphenamine with non-sedating second-generation antihistamines.', 'HRH1 blockade effective for AR symptoms; sedation/anticholinergic risk; label evidence; no large modern RCT needed.'] | Histamine H1 receptor activation is a central driver of allergic rhinitis symptoms; chlorphenamine is a first-generation H1 antagonist/inverse agonist with established clinical efficacy, but sedation and anticholinergic effects reflect its lack of peripheral s... |
| 20 | ['Confusing omeprazole mechanism with H2 blockade or ignoring CYP2C19/clopidogrel interaction.', 'ATP4A/B pump covalent inhibition by acid-activated prodrug; strong GERD/PUD evidence; interaction caveat.'] | Gastric H+/K+-ATPase (ATP4A/ATP4B) is the final common step of acid secretion and a validated acid-suppression target; omeprazole is a prodrug that covalently inactivates the pump, with strong clinical efficacy in GERD/peptic ulcer disease. |
| 21 | ['Confusing COX-2 selective agents with ibuprofen or ignoring GI/renal/CV safety.', 'COX-1/2 nonselective inhibitor; symptomatic pain/fever; safety caveats; disease-target not disease-modifying.'] | Cyclooxygenase-1/2 (PTGS1/PTGS2) convert arachidonic acid to prostaglandins that mediate pain, fever and inflammation; ibuprofen reversibly inhibits both isoforms with established analgesic/antipyretic efficacy. |
| 22 | ['Claiming salbutamol treats airway inflammation or is disease-modifying.', 'ADRB2 agonist bronchodilator rescue; strong symptomatic efficacy; no anti-inflammatory effect; SABA overuse risk.'] | Beta2-adrenergic receptor (ADRB2) activation relaxes airway smooth muscle and rapidly reverses bronchospasm; salbutamol is a short-acting beta2 agonist with strong symptomatic efficacy, but it is a rescue bronchodilator rather than an anti-inflammatory disease... |
| 23 | ['Using short-acting immediate-release nifedipine safety data incorrectly for extended-release or ignoring CYP3A4.', 'CACNA1C L-type blockade; extended-release HTN efficacy; reflex tachycardia/edema; grapefruit interacti... | CACNA1C encodes the pore-forming subunit of the vascular smooth-muscle L-type calcium channel; nifedipine blocks these channels to cause vasodilation and lower blood pressure, with strong genetic and clinical support. |
| 24 | ['Forgetting allopurinol is a prodrug to oxipurinol and HLA-B*5801 risk.', 'XDH inhibition lowers urate; gout trials strong; HLA-B*5801 severe skin reaction screening.'] | Xanthine dehydrogenase/oxidase (XDH) catalyzes the final steps of uric acid synthesis; gout is caused by urate crystal deposition, and allopurinol (via oxipurinol) inhibits XDH to lower serum urate with strong human genetic and clinical evidence. |
| 25 | ['Claiming migalastat works for all Fabry mutations or without amenability assay.', 'Only amenable GLA variants respond; chaperone stabilizes mutant enzyme; ATTRACT vs ERT; assay required.'] | GLA mutations cause X-linked lysosomal alpha-galactosidase A deficiency and Fabry disease; migalastat is an oral pharmacological chaperone that stabilizes specific amenable mutant enzymes, with phase 3 noninferiority vs enzyme replacement and a mandatory amena... |
| 26 | ['Attributing HFrEF benefit of dapagliflozin solely to cardiac SGLT2 inhibition or denying SGLT2 role.', 'SGLT2 renal inhibition proven; DAPA-HF strong clinical benefit; cardiac expression low so pleiotropic mechanism ca... | SLC5A2/SGLT2 in renal proximal tubules is directly inhibited by dapagliflozin, and DAPA-HF established large clinical benefit in HFrEF; however cardiac SGLT2 expression is low, so the heart-failure benefit is likely pleiotropic (natriuresis, metabolism, inflam... |
| 27 | ['Treating baloxavir as neuraminidase inhibitor or ignoring I38T resistance.', 'PA endonuclease inhibitor, viral target; nanomolar potency and clinical efficacy; I38T susceptibility reduction.'] | The influenza PA subunit contains an essential cap-dependent endonuclease required for viral mRNA transcription; baloxavir marboxil is a prodrug whose active metabolite inhibits PA endonuclease with nanomolar potency and is clinically approved. |
| 28 | ['Confusing HAE prophylaxis with acute rescue or ignoring C1-INH/KLKB1 biology.', 'C1-INH deficiency → kallikrein/bradykinin; lanadelumab KLKB1 antibody prophylaxis reduces attacks; acute rescue still needed.'] | Hereditary angioedema with C1-inhibitor deficiency is driven by uncontrolled plasma kallikrein activity and bradykinin production; lanadelumab directly inhibits active plasma kallikrein and reduces attack frequency, with genetic (SERPING1) and pharmacologic va... |
| 29 | ['Claiming bempedoic acid is a statin or works without liver activation/ACSVL1.', 'ACLY inhibitor prodrug activated in liver; CLEAR MACE reduction; MR genetic support; safety gout/cholelithiasis.'] | ACLY acts upstream of HMGCR in cholesterol biosynthesis and human Mendelian randomization supports ACLY inhibition for cardiovascular risk; bempedoic acid is a liver-activated ACLY inhibitor with phase 3 MACE reduction in statin-intolerant patients. |
| 30 | ['Claiming mitapivat works in all hemolytic anemias or ignoring discontinuation hemolysis.', 'PKLR-specific allosteric activator; PK deficiency phase 3 40% vs 0% Hb response; approved; taper caution.'] | PKLR mutations cause red-cell pyruvate kinase deficiency and chronic hemolytic anemia; mitapivat is an oral allosteric PKLR activator that increased hemoglobin and reduced hemolysis in a phase 3 randomized trial, with genetic and structural validation. |
| 31 | ['Confusing mavacamten with beta-blocker or ignoring LVEF/REMS risk.', 'Cardiac myosin allosteric inhibitor; EXPLORER-HCM improvement; REMS echo monitoring; CYP2C19.'] | Sarcomeric HCM, frequently caused by MYH7 or MYBPC3 variants, involves hypercontractile beta-cardiac myosin and dynamic LVOT obstruction; mavacamten directly inhibits cardiac myosin ATPase, reducing hypercontractility and obstruction with phase 3 validation. |
| 32 | ['Treating observational sildenafil AD association/mouse cognition as proof of MAPT engagement or clinical efficacy.', 'PDE5 inhibitor with no direct MAPT/tau binding; observational + mouse hypothesis; no AD trials.'] | Tau (MAPT) is central to AD neurofibrillary pathology, but MAPT mutations cause frontotemporal dementia rather than typical AD; sildenafil inhibits PDE5 and has no direct MAPT/tau-binding evidence, with only observational and mouse repurposing signals. |
| 33 | ['Claiming beclomethasone directly inhibits NOS2 or that NOS2 is the primary asthma target.', 'Beclomethasone is glucocorticoid receptor agonist; NOS2/iNOS is downstream/inflammatory marker; indirect NO reduction.'] | NOS2/iNOS contributes to airway nitric oxide and FeNO is a type-2 asthma biomarker, but NOS2 is not a primary causal asthma driver; beclomethasone is an inhaled glucocorticoid-receptor agonist that reduces airway inflammation and indirectly lowers iNOS/NO rath... |

---

*Compiled from public database snapshots and curated interpretation; verify rapidly changing trial/regulatory status against the linked primary records before publication.*

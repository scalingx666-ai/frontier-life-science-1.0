# Task 33 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 33 — asthma → NOS2 → beclomethasone

**Category:** Inhaled corticosteroid acting via glucocorticoid receptor, not a direct NOS2 inhibitor
**Indication status:** Beclomethasone dipropionate (QVAR etc.) approved 1976; indicated for maintenance treatment of asthma, not acute bronchospasm
**Disease→target grade:** MODERATE
**Target→drug grade:** WEAK
**One-line assessment:** NOS2/iNOS contributes to airway nitric oxide and FeNO is a type-2 asthma biomarker, but NOS2 is not a primary causal asthma driver; beclomethasone is an inhaled glucocorticoid-receptor agonist that reduces airway inflammation and indirectly lowers iNOS/NO rather than binding NOS2.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0004979** — asthma; Wikipedia |
| Target(s) | **NOS2**; MyGene symbol NOS2, Entrez 4843, Ensembl ENSG00000007171; UniProt P35228 (NOS2_HUMAN), 1153 aa; OT target ENSG00000007171; synonyms Nitric oxide synthase, inducible, HEP-NOS, Inducible NOS |
| Drug | ChEMBL CHEMBL1200500; pref_name BECLOMETHASONE DIPROPIONATE; max phase 4.0; first approval 1976; type Small molecule; ATC R03BA01, D07AC15, R01AD01, A07EA07; DrugBank Beclomethasone dipropionate; PubChem CID 21700; formula C28H37ClO7; MW 521.0; InChIKey KUVIULQEHSCUHY-XYWKZLDCSA-N; UNII 5B307S63B2 |
| Selected PDB | 1NSI, 2LL6, 2NSI, 3E7G, 3EJ8, 3HR4, 7D76, 7D77 |

### Disease background

- **Open Targets description:** A bronchial disease that is characterized by chronic inflammation and narrowing of the airways, which is caused by a combination of environmental and genetic factors resulting in recurring periods of wheezing (a whistling sound while breathing), chest tightness, shortness of breath, mucus production and coughing. The symptoms appear due to a variety of triggers such as allergens, irritants, respiratory infections, weather changes, exercise, stress, reflux disease, medications, foods and emotional anxiety.
- **Therapeutic areas:** phenotype, respiratory or thoracic disease
- **Wikipedia summary (snapshot):** Asthma is a common long-term inflammatory disease of the airways. It is characterized by variable and recurring symptoms and reduced lung function. Symptoms include episodes of wheezing, coughing, chest tightness, and shortness of breath. A sudden worsening of asthma symptoms sometimes called an asthma attack or an asthma exacerbation can occur when allergens, pollen, dust, or other particles are inhaled into the lungs, causing the bronchioles to constrict and produce mucus, which then restricts oxygen flow to the alveoli. These may occur a few times a day or a few times per week. Depending on the person, asthma symptoms may become worse at night or with exercise.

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

### Key references (background only; never cite as evidence)

- Increased expression of inducible nitric oxide synthase and cyclo-oxygenase-2 in the airway epithelium of asthmatic subjects and regulation by corticosteroid treatment. 2001. Thorax. Redington AE, Meng QH, Springall DR, Evans TJ, Créminon C, Maclouf J, Holgate ST, Howarth PH, Polak JM.. PMID 11312402 DOI
- Understanding the Cellular Sources of the Fractional Exhaled Nitric Oxide (FeNO) and Its Role as a Biomarker of Type 2 Inflammation in Asthma. 2022. BioMed research international. Escamilla-Gil JM, Fernandez-Nieto M, Acevedo N.. PMID 35547356 DOI
- Epithelial inducible nitric oxide synthase activity is the major determinant of nitric oxide concentration in exhaled breath. 2004. Thorax. Lane C, Knight D, Burgess S, Franklin P, Horak F, Legg J, Moeller A, Stick S.. PMID 15333851 DOI
- Contribution of nitric oxide synthases 1, 2, and 3 to airway hyperresponsiveness and inflammation in a murine model of asthma. 1999. The Journal of experimental medicine. De Sanctis GT, MacLean JA, Hamada K, Mehta S, Scott JA, Jiao A, Yandava CN, Kobzik L, Wolyniec WW, Fabian AJ, Venugopal.... PMID 10330441 DOI

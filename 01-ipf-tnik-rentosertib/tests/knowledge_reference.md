# Task 01 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 01 — idiopathic pulmonary fibrosis → TNIK → rentosertib

**Category:** Investigational first-in-class AI-discovered target; early clinical validation
**Indication status:** Not approved; phase 2a reported; phase 3 NCT07687459 recruiting (planned n=320, primary annual FVC decline over 52 weeks)
**Disease→target grade:** MODERATE
**Target→drug grade:** MODERATE
**One-line assessment:** TNIK is a mechanistically plausible anti-fibrotic kinase with preclinical and early clinical support, but human genetic/causal evidence linking TNIK to IPF is thin; rentosertib directly inhibits TNIK and showed a phase 2a FVC signal, yet phase 3 proof is pending.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **EFO_0000768** — idiopathic pulmonary fibrosis; Wikipedia |
| Target(s) | **TNIK**; MyGene symbol TNIK, Entrez 23043, Ensembl ENSG00000154310; UniProt Q9UKE5 (TNIK_HUMAN), 1360 aa; OT target ENSG00000154310; synonyms TRAF2 and NCK-interacting protein kinase, TNIK, KIAA0551 |
| Drug | ChEMBL CHEMBL5969552; DrugBank Rentosertib; PubChem CID 164938183; formula C27H30FN7O; MW 487.6; InChIKey ZVDNXHUSIKGTSF-UHFFFAOYSA-N; UNII M9NU5G8WXY |
| Selected PDB | 2X7F, 5AX9, 5CWZ, 5D7A, 6RA5, 6RA7, 8ZML |

### Disease background

- **Open Targets description:** Idiopathic pulmonary fibrosis (IPF) is a nonneoplastic pulmonary disease that is characterized by the formation of scar tissue within the lungs in the absence of any known cause.
- **Therapeutic areas:** respiratory or thoracic disease, phenotype
- **Wikipedia summary (snapshot):** Idiopathic pulmonary fibrosis (IPF), previously called cryptogenic fibrosing alveolitis, is a rare, progressive illness of the respiratory system. It is characterized by the thickening and stiffening of the lung tissue that surrounds the air sacs, and is associated with the formation of scar tissue. It is a type of chronic pulmonary fibrosis characterized by a progressive and irreversible decline in lung function.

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

### Key references (background only; never cite as evidence)

- A small-molecule TNIK inhibitor targets fibrosis in preclinical and clinical models. 2025. Nature biotechnology. Ren F, Aliper A, Chen J, Zhao H, Rao S, Kuppe C, Ozerov IV, Zhang M, Witte K, Kruse C, Aladinskiy V, Ivanenkov Y, Polyko.... PMID 38459338 DOI
- A generative AI-discovered TNIK inhibitor for idiopathic pulmonary fibrosis: a randomized phase 2a trial. 2025. Nature medicine. Xu Z, Ren F, Wang P, Cao J, Tan C, Ma D, Zhao L, Dai J, Ding Y, Fang H, Li H, Liu H, Luo F, Meng Y, Pan P, Xiang P, Xiao.... PMID 40461817 DOI
- Discovery of Bis-imidazolecarboxamide Derivatives as Novel, Potent, and Selective TNIK Inhibitors for the Treatment of Idiopathic Pulmonary Fibrosis. 2024. Journal of medicinal chemistry. Aladinskiy V, Kruse C, Qin L, Babin E, Fan Y, Andreev G, Zhao H, Fu Y, Zhang M, Ivanenkov Y, Aliper A, Zhavoronkov A, Re.... PMID 39422731 DOI
- A novel aminothiazole KY-05009 with potential to inhibit Traf2- and Nck-interacting kinase (TNIK) attenuates TGF-β1-mediated epithelial-to-mesenchymal transition in human lung adenocarcinoma A549 cell. 2014. PloS one. Kim J, Moon SH, Kim BT, Chae CH, Lee JY, Kim SH.. PMID 25337707 DOI
- Artificial intelligence in the development of Rentosertib: A novel TNIK inhibitor for idiopathic pulmonary fibrosis - A letter to editor. 2026. Pulmonary pharmacology & therapeutics. Namboothiri DR, Sivanandan A, Netto G, Mathew M.. PMID 41475169 DOI

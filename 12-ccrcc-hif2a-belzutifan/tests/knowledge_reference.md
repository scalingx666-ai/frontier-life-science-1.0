# Task 12 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 12 — clear cell renal cell carcinoma → EPAS1 → belzutifan

**Category:** Approved first-in-class HIF-2alpha inhibitor (VHL-associated ccRCC and advanced RCC)
**Indication status:** Belzutifan (Welireg) FDA approved 2021 for VHL disease-associated RCC/other VHL tumors; later approved for advanced RCC after prior therapy
**Disease→target grade:** STRONG
**Target→drug grade:** STRONG
**One-line assessment:** VHL loss in clear-cell renal cell carcinoma drives constitutive HIF-2alpha (EPAS1) activation, making hypoxic signaling a genetically validated driver; belzutifan directly binds HIF-2alpha and has phase 2/3 clinical validation.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0005005** — clear cell renal carcinoma; Wikipedia |
| Target(s) | **EPAS1**; MyGene symbol EPAS1, Entrez 2034, Ensembl ENSG00000116016; UniProt Q99814 (EPAS1_HUMAN), 870 aa; OT target ENSG00000116016; synonyms Endothelial PAS domain-containing protein 1, EPAS-1, bHLHe73 |
| Drug | ChEMBL CHEMBL4585668; pref_name BELZUTIFAN; max phase 4.0; first approval 2021; type Small molecule; ATC L01XX74; DrugBank Belzutifan; PubChem CID 117947097; formula C17H12F3NO4S; MW 383.3; InChIKey LOMMPXLFBTZENJ-ZACQAIPSSA-N; UNII 7K28NB895L |
| Selected PDB | 1P97, 2A24, 3F1N, 3F1O, 3F1P, 3H7W, 7W80 |

### Disease background

- **Open Targets description:** A malignant epithelial neoplasm of the kidney characterized by the presence of lipid-containing clear cells within a vascular network. The tumor may metastasize to unusual sites and late metastasis is common.
- **Therapeutic areas:** urinary system disorder, cancer or benign tumor, phenotype
- **Wikipedia summary (snapshot):** Renal cell carcinoma (RCC) is a kidney cancer that originates in the lining of the proximal convoluted tubule, a part of the very small tubes in the kidney that transport primary urine. RCC is the most common type of kidney cancer in adults, responsible for approximately 90–95% of cases. It is more common in men. It is most commonly diagnosed in the elderly.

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

### Key references (background only; never cite as evidence)

- Belzutifan for Renal Cell Carcinoma in von Hippel-Lindau Disease. 2021. The New England journal of medicine. Jonasch E, Donskov F, Iliopoulos O, Rathmell WK, Narayan VK, Maughan BL, Oudard S, Else T, Maranchie JK, Welsh SJ, Thama.... PMID 34818478 DOI
- Inhibition of hypoxia-inducible factor-2α in renal cell carcinoma with belzutifan: a phase 1 trial and biomarker analysis. 2021. Nature medicine. Choueiri TK, Bauer TM, Papadopoulos KP, Plimack ER, Merchan JR, McDermott DF, Michaelson MD, Appleman LJ, Thamake S, Per.... PMID 33888901 DOI
- On-target efficacy of a HIF-2α antagonist in preclinical kidney cancer models. 2016. Nature. Cho H, Du X, Rizzi JP, Liberzon E, Chakraborty AA, Gao W, Carvo I, Signoretti S, Bruick RK, Josey JA, Wallace EM, Kaelin.... PMID 27595393 DOI
- Belzutifan versus Everolimus for Advanced Renal-Cell Carcinoma. 2024. The New England journal of medicine. Choueiri TK, Powles T, Peltola K, de Velasco G, Burotto M, Suarez C, Ghatalia P, Iacovelli R, Lam ET, Verzoni E, Gümüş M.... PMID 39167807 DOI
- Genome-wide association study of renal cell carcinoma identifies two susceptibility loci on 2p21 and 11q13.3. 2011. Nature genetics. Purdue MP, Johansson M, Zelenika D, Toro JR, Scelo G, Moore LE, Prokhortchouk E, Wu X, Kiemeney LA, Gaborieau V, Jacobs.... PMID 21131975 DOI

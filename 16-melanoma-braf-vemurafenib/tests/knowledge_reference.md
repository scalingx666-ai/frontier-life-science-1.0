# Task 16 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 16 — BRAF V600E melanoma → BRAF → vemurafenib

**Category:** Approved BRAF V600E inhibitor (BRAF V600E melanoma)
**Indication status:** Vemurafenib (Zelboraf) FDA approved 2011 for BRAF V600E-mutant unresectable/metastatic melanoma; also Erdheim-Chester disease
**Disease→target grade:** STRONG
**Target→drug grade:** STRONG
**One-line assessment:** BRAF V600E is a founding oncogenic driver in about half of cutaneous melanomas; vemurafenib directly inhibits mutant BRAF V600E and improves survival, establishing a strong biomarker-defined disease-target-drug chain.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0005105** — melanoma; Wikipedia |
| Target(s) | **BRAF**; MyGene symbol BRAF, Entrez 673, Ensembl ENSG00000157764; UniProt P15056 (BRAF_HUMAN), 766 aa; OT target ENSG00000157764; synonyms Serine/threonine-protein kinase B-raf, BRAF, BRAF1 |
| Drug | ChEMBL CHEMBL1229517; pref_name VEMURAFENIB; max phase 4.0; first approval 2011; type Small molecule; ATC L01EC01; DrugBank Vemurafenib; PubChem CID 42611257; formula C23H18ClF2N3O3S; MW 489.9; InChIKey GPXBXXGIAQBQNI-UHFFFAOYSA-N; UNII 207SMY3FQT |
| Selected PDB | 1UWH, 1UWJ, 2FB8, 2L05, 3C4C, 3D4Q, 4RZV, 5HES, 3OG7 |

### Disease background

- **Open Targets description:** A malignant, usually aggressive tumor composed of atypical, neoplastic melanocytes. Most often, melanomas arise in the skin (cutaneous melanomas) and include the following histologic subtypes: superficial spreading melanoma, nodular melanoma, acral lentiginous melanoma, and lentigo maligna melanoma. Cutaneous melanomas may arise from acquired or congenital melanocytic or dysplastic nevi. Melanomas may also arise in other anatomic sites including the gastrointestinal system, eye, urinary tract, and reproductive system. Melanomas frequently metastasize to lymph nodes, liver, lungs, and brain.
- **Therapeutic areas:** cancer or benign tumor
- **Wikipedia summary (snapshot):** Melanoma is a type of cancer, typically skin cancer; it develops from the melanin-producing cells known as melanocytes. It typically occurs in the skin, but may rarely occur in the mouth, intestines, or eye. In very rare cases melanoma can also happen in the lung, which is known as primary pulmonary melanoma and only happens in 0.01% of primary lung tumors.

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

### Key references (background only; never cite as evidence)

- Improved survival with vemurafenib in melanoma with BRAF V600E mutation. 2011. The New England journal of medicine. Chapman PB, Hauschild A, Robert C, Haanen JB, Ascierto P, Larkin J, Dummer R, Garbe C, Testori A, Maio M, Hogg D, Loriga.... PMID 21639808 DOI
- Survival in BRAF V600-mutant advanced melanoma treated with vemurafenib. 2012. The New England journal of medicine. Sosman JA, Kim KB, Schuchter L, Gonzalez R, Pavlick AC, Weber JS, McArthur GA, Hutson TE, Moschos SJ, Flaherty KT, Herse.... PMID 22356324 DOI
- Mutations of the BRAF gene in human cancer. 2002. Nature. Davies H, Bignell GR, Cox C, Stephens P, Edkins S, Clegg S, Teague J, Woffendin H, Garnett MJ, Bottomley W, Davis N, Dic.... PMID 12068308 DOI
- Distinct sets of genetic alterations in melanoma. 2005. The New England journal of medicine. Curtin JA, Fridlyand J, Kageshita T, Patel HN, Busam KJ, Kutzner H, Cho KH, Aiba S, Bröcker EB, LeBoit PE, Pinkel D, Bas.... PMID 16291983 DOI

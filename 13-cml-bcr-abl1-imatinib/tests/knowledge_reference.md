# Task 13 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 13 — chronic myeloid leukemia → ABL1/BCR → imatinib

**Category:** Approved BCR-ABL1 tyrosine kinase inhibitor (chronic myeloid leukemia)
**Indication status:** Imatinib FDA approved 2001 for Philadelphia chromosome-positive CML (also KIT/PDGFR-driven diseases)
**Disease→target grade:** STRONG
**Target→drug grade:** STRONG
**One-line assessment:** BCR-ABL1 is the defining driver oncogene of CML; imatinib directly inhibits BCR-ABL1 ATP binding and transformed CML from a fatal disease into a manageable chronic condition, making this the canonical strong-strong triplet.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0011996** — chronic myeloid leukemia; Wikipedia |
| Target(s) | **ABL1**; MyGene symbol ABL1, Entrez 25, Ensembl ENSG00000097007; UniProt P00519 (ABL1_HUMAN), 1130 aa; OT target ENSG00000097007; synonyms Tyrosine-protein kinase ABL1, ABL1, ABL<br>**BCR**; MyGene symbol BCR, Entrez 613, Ensembl ENSG00000186716; UniProt P11274 (BCR_HUMAN), 1271 aa; OT target ENSG00000186716; synonyms Breakpoint cluster region protein, BCR, BCR1 |
| Drug | ChEMBL CHEMBL941; pref_name IMATINIB; max phase 4.0; first approval 2001; type Small molecule; ATC L01EA01; DrugBank Imatinib; PubChem CID 5291; formula C29H31N7O; MW 493.6; InChIKey KTUFNOKKBVMGRW-UHFFFAOYSA-N; UNII BKJ8M8G5HI |
| Selected PDB | 1AB2, 1AWO, 1BBZ, 1JU5, 1OPL, 1ZZP, 1K1F, 2AIN, 5N6R, 5N7E |

### Disease background

- **Open Targets description:** A chronic myeloproliferative neoplasm characterized by the expression of the BCR-ABL1 fusion gene. It presents with neutrophilic leukocytosis. It can appear at any age, but it mostly affects middle aged and older individuals. Patients usually present with fatigue, weight loss, anemia, night sweats, and splenomegaly. If untreated, it follows a biphasic or triphasic natural course; an initial indolent chronic phase which is followed by an accelerated phase, a blast phase, or both. Allogeneic stem cell transplantation and tyrosine kinase inhibitors delay disease progression and prolong overall survival.
- **Therapeutic areas:** genetic, familial or congenital disease, musculoskeletal or connective tissue disease, immune system disorder, hematologic disorder, cancer or benign tumor
- **Wikipedia summary (snapshot):** Chronic myelogenous leukemia (CML), also known as chronic myeloid leukemia or Philadelphia chromosome positive chronic myelogenous leukemia is a cancer of the white blood cells. It is characterized by an increased and unregulated growth of myeloid cells in the bone marrow and the accumulation of these cells in the blood. CML is a clonal bone marrow stem cell disorder in which a proliferation of mature granulocytes and their precursors is found; a characteristic increase in basophils is clinically relevant. It is a type of myeloproliferative neoplasm associated with a characteristic chromosomal translocation called the Philadelphia chromosome. Cancerous growths in white blood cells or other myeloid tissue that are Philadelphia chromosome negative, termed Philadelphia chromosome negative myeloproliferative neoplasms are described elsewhere.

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

### Key references (background only; never cite as evidence)

- Five-year follow-up of patients receiving imatinib for chronic myeloid leukemia. 2006. The New England journal of medicine. Druker BJ, Guilhot F, O'Brien SG, Gathmann I, Kantarjian H, Gattermann N, Deininger MW, Silver RT, Goldman JM, Stone RM,.... PMID 17151364 DOI
- European LeukemiaNet 2020 recommendations for treating chronic myeloid leukemia. 2020. Leukemia. Hochhaus A, Baccarani M, Silver RT, Schiffer C, Apperley JF, Cervantes F, Clark RE, Cortes JE, Deininger MW, Guilhot F,.... PMID 32127639 DOI
- European LeukemiaNet recommendations for the management of chronic myeloid leukemia: 2013. 2013. Blood. Baccarani M, Deininger MW, Rosti G, Hochhaus A, Soverini S, Apperley JF, Cervantes F, Clark RE, Cortes JE, Guilhot F, Hj.... PMID 23803709 DOI

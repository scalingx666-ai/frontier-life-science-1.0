# Task 04 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 04 — ER-positive RB-deficient breast cancer → PRMT5 → pemrametostat

**Category:** Investigational PRMT5 inhibitor in ER+/RB-deficient breast cancer (CDK4/6-inhibitor resistance)
**Indication status:** Not approved; pemrametostat (GSK3326595) max phase 2; phase 1 completed; breast cancer window trial completed; an MDS trial terminated
**Disease→target grade:** MODERATE
**Target→drug grade:** STRONG
**One-line assessment:** PRMT5 is a genetically defined vulnerability in RB-deficient ER+ breast cancer after CDK4/6-inhibitor resistance, with strong preclinical mechanistic data; pemrametostat directly inhibits PRMT5, but clinical benefit in this subtype is not established.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0006512** — estrogen-receptor positive breast cancer; Wikipedia |
| Target(s) | **PRMT5**; MyGene symbol PRMT5, Entrez 10419, Ensembl ENSG00000100462; UniProt O14744 (ANM5_HUMAN), 637 aa; OT target ENSG00000100462; synonyms Protein arginine N-methyltransferase 5, Protein arginine N-methyltransferase 5, N-terminally processed, PRMT5 |
| Drug | ChEMBL CHEMBL4466233; pref_name PEMRAMETOSTAT; max phase 2.0; type Small molecule; DrugBank Pemrametostat; PubChem CID 90241742; UNII VXT8SZ6875 |
| Selected PDB | 4GQB, 4X60, 4X61, 4X63, 5C9Z, 5EMJ, 9MGL |

### Disease background

- **Open Targets description:** A subtype of breast cancer that is estrogen-receptor positive
- **Therapeutic areas:** reproductive system or breast disease, cancer or benign tumor
- **Wikipedia summary (snapshot):** Breast cancer is a cancer that develops from breast tissue. Signs of breast cancer may include: a lump in the breast, a change in breast shape, dimpling of the skin, milk rejection, fluid coming from the nipple, a newly inverted nipple, or a red or scaly patch of skin. In those with distant spread of the disease, there may be bone pain, swollen lymph nodes, shortness of breath, or yellow skin.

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

### Key references (background only; never cite as evidence)

- PRMT5 is an actionable therapeutic target in CDK4/6 inhibitor-resistant ER+/RB-deficient breast cancer. 2024. Nature communications. Lin CC, Chang TC, Wang Y, Guo L, Gao Y, Bikorimana E, Lemoff A, Fang YV, Zhang H, Zhang Y, Ye D, Soria-Bretones I, Serve.... PMID 38480701 DOI
- Phase Ib and dose-expansion study of GSK3326595, a PRMT5 inhibitor as monotherapy and in combination with pembrolizumab in patients with advanced cancers. 2025. Annals of oncology : official journal of the European Societ.... Gounder MM, Martin-Romano P, Italiano A, Siu LL, Cassier PA, Falchook GS, Lossos IS, Rasco DW, Hilton JF, McKean MA, Opd.... PMID 40935292 DOI
- PRMT5 Is a Critical Regulator of Breast Cancer Stem Cell Function via Histone Methylation and FOXP1 Expression. 2017. Cell reports. Chiang K, Zielinska AE, Shaaban AM, Sanchez-Bailon MP, Jarrold J, Clarke TL, Zhang J, Francis A, Jones LJ, Smith S, Barb.... PMID 29262329 DOI
- LLY-283, a Potent and Selective Inhibitor of Arginine Methyltransferase 5, PRMT5, with Antitumor Activity. 2018. ACS medicinal chemistry letters. Bonday ZQ, Cortez GS, Grogan MJ, Antonysamy S, Weichert K, Bocchinfuso WP, Li F, Kennedy S, Li B, Mader MM, Arrowsmith C.... PMID 30034588 DOI

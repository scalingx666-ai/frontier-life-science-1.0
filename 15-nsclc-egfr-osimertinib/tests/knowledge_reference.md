# Task 15 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 15 — EGFR-mutant non-small cell lung cancer → EGFR → osimertinib

**Category:** Approved third-generation EGFR tyrosine kinase inhibitor (EGFR-mutant NSCLC)
**Indication status:** Osimertinib (Tagrisso) FDA approved 2015 for EGFR T790M-mutant NSCLC; expanded to first-line EGFR-mutant NSCLC, adjuvant therapy and combination settings
**Disease→target grade:** STRONG
**Target→drug grade:** STRONG
**One-line assessment:** Activating EGFR mutations (exon 19 deletion, L858R) define a major oncogenic NSCLC subset; osimertinib covalently inhibits mutant EGFR (including T790M) and improves survival, making both links strong and clinically biomarker-defined.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0005233** — non-small cell lung carcinoma; Wikipedia |
| Target(s) | **EGFR**; MyGene symbol EGFR, Entrez 1956, Ensembl ENSG00000146648; UniProt P00533 (EGFR_HUMAN), 1210 aa; OT target ENSG00000146648; synonyms Epidermal growth factor receptor, EGFR, ERBB |
| Drug | ChEMBL CHEMBL3353410; pref_name OSIMERTINIB; max phase 4.0; first approval 2015; type Small molecule; ATC L01EB04; DrugBank Osimertinib; PubChem CID 71496458; formula C28H33N7O2; MW 499.6; InChIKey DUYJMQONPNNFPI-UHFFFAOYSA-N; UNII 3C06JJ0Z2O |
| Selected PDB | 1IVO, 1M14, 1M17, 1MOX, 1NQL, 1XKK, 6LUD, 6HVE, 7JXM |

### Disease background

- **Open Targets description:** A group of at least three distinct histological types of lung cancer, including non-small cell squamous cell carcinoma, adenocarcinoma, and large cell carcinoma. Non-small cell lung carcinomas have a poor response to conventional chemotherapy.
- **Therapeutic areas:** respiratory or thoracic disease, cancer or benign tumor, phenotype
- **Wikipedia summary (snapshot):** Non-small-cell lung cancer (NSCLC), or non-small-cell lung carcinoma, is a type of epithelial lung cancer other than small-cell lung cancer (SCLC). Non-small-cell lung cancer accounts for about 85% of all lung cancers. As a class, non-small-cell lung cancers are relatively insensitive to chemotherapy, compared to small-cell carcinoma. When possible, they are primarily treated by surgical resection with curative intent, although chemotherapy has been used increasingly both preoperatively and postoperatively.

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

### Key references (background only; never cite as evidence)

- Osimertinib in Untreated EGFR-Mutated Advanced Non-Small-Cell Lung Cancer. 2018. The New England journal of medicine. Soria JC, Ohe Y, Vansteenkiste J, Reungwetwattana T, Chewaskulyong B, Lee KH, Dechaphunkul A, Imamura F, Nogami N, Kurat.... PMID 29151359 DOI
- Osimertinib or Platinum-Pemetrexed in EGFR T790M-Positive Lung Cancer. 2017. The New England journal of medicine. Mok TS, Wu Y-L, Ahn M-J, Garassino MC, Kim HR, Ramalingam SS, Shepherd FA, He Y, Akamatsu H, Theelen WS, Lee CK, Sebasti.... PMID 27959700 DOI
- Activating mutations in the epidermal growth factor receptor underlying responsiveness of non-small-cell lung cancer to gefitinib. 2004. The New England journal of medicine. Lynch TJ, Bell DW, Sordella R, Gurubhagavatula S, Okimoto RA, Brannigan BW, Harris PL, Haserlat SM, Supko JG, Haluska FG.... PMID 15118073 DOI
- EGFR mutations in lung cancer: correlation with clinical response to gefitinib therapy. 2004. Science (New York, N.Y.). Paez JG, Jänne PA, Lee JC, Tracy S, Greulich H, Gabriel S, Herman P, Kaye FJ, Lindeman N, Boggon TJ, Naoki K, Sasaki H,.... PMID 15118125 DOI

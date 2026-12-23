# Task 26 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 26 — heart failure with reduced ejection fraction → SLC5A2 → dapagliflozin

**Category:** Approved SGLT2 inhibitor for HFrEF/CKD/T2D; cardiac benefit mechanism incompletely explained by SGLT2
**Indication status:** Dapagliflozin (Farxiga) approved 2012 for type 2 diabetes; 2020 for HFrEF and CKD; 2021 for HFpEF in some regions
**Disease→target grade:** STRONG
**Target→drug grade:** STRONG
**One-line assessment:** SLC5A2/SGLT2 in renal proximal tubules is directly inhibited by dapagliflozin, and DAPA-HF established large clinical benefit in HFrEF; however cardiac SGLT2 expression is low, so the heart-failure benefit is likely pleiotropic (natriuresis, metabolism, inflammation) rather than solely cardiac SGLT2 blockade.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0005252** — heart failure; Wikipedia |
| Target(s) | **SLC5A2**; MyGene symbol SLC5A2, Entrez 6524, Ensembl ENSG00000140675; UniProt P31639 (SC5A2_HUMAN), 672 aa; OT target ENSG00000140675; synonyms Sodium/glucose cotransporter 2, Na(+)/glucose cotransporter 2, SLC5A2 |
| Drug | ChEMBL CHEMBL429910; pref_name DAPAGLIFLOZIN; max phase 4.0; first approval 2012; type Small molecule; ATC A10BK01; DrugBank Dapagliflozin; PubChem CID 9887712; formula C21H25ClO6; MW 408.9; InChIKey JVHXJTBJCFBINQ-ADAARDCZSA-N; UNII 1ULL0QJ8UC |
| Selected PDB | 7VSI, 7YNJ, 7YNK, 8HB0, 8HDH, 8HEZ, 9JX4, 8Z7W |

### Disease background

- **Open Targets description:** Inability of the heart to pump blood at an adequate rate to meet tissue metabolic requirements. Clinical symptoms of heart failure include: unusual dyspnea on light exertion, recurrent dyspnea occurring in the supine position, fluid retention or rales, jugular venous distension, pulmonary edema on physical exam, or pulmonary edema on chest x-ray presumed to be cardiac dysfunction.
- **Therapeutic areas:** cardiovascular disorder
- **Wikipedia summary (snapshot):** Heart failure (HF), also known as congestive heart failure (CHF), is a syndrome caused by an impairment in the heart's ability to fill with and pump blood.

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

### Key references (background only; never cite as evidence)

- Dapagliflozin in Patients with Heart Failure and Reduced Ejection Fraction. 2019. The New England journal of medicine. McMurray JJV, Solomon SD, Inzucchi SE, Køber L, Kosiborod MN, Martinez FA, Ponikowski P, Sabatine MS, Anand IS, Bělohláv.... PMID 31535829 DOI
- Dapagliflozin and Cardiovascular Outcomes in Type 2 Diabetes. 2019. The New England journal of medicine. Wiviott SD, Raz I, Bonaca MP, Mosenzon O, Kato ET, Cahn A, Silverman MG, Zelniker TA, Kuder JF, Murphy SA, Bhatt DL, Lei.... PMID 30415602 DOI
- Development of SGLT1 and SGLT2 inhibitors. 2018. Diabetologia. Rieg T, Vallon V.. PMID 30132033 DOI
- Sodium-glucose cotransporter 2 inhibitors, inflammation, and heart failure: a two-sample Mendelian randomization study. 2024. Cardiovascular diabetology. Guo W, Zhao L, Huang W, Chen J, Zhong T, Yan S, Hu W, Zeng F, Peng C, Yan H.. PMID 38566143 DOI
- Genetic Variation in Sodium-glucose Cotransporter 2 and Heart Failure. 2021. Clinical pharmacology and therapeutics. Katzmann JL, Mason AM, März W, Kleber ME, Niessner A, Blüher M, Speer T, Laufs U.. PMID 33405238 DOI

# Task 03 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 03 — COVID-19 → AAK1 → baricitinib

**Category:** Approved JAK1/2 inhibitor repurposed for COVID-19; AAK1 is a proposed off-target mechanism
**Indication status:** Baricitinib approved for rheumatoid arthritis (2017); authorized/approved for hospitalized COVID-19 in several jurisdictions; mechanism of COVID benefit attributed primarily to JAK1/JAK2 inhibition
**Disease→target grade:** WEAK
**Target→drug grade:** MODERATE
**One-line assessment:** AAK1 is a plausible host-dependency kinase with in vitro antiviral support, but human COVID-19 causal evidence for AAK1 is weak; baricitinib directly inhibits AAK1 at nanomolar concentrations as an off-target, yet its clinical COVID-19 efficacy is explained by JAK1/2 anti-inflammatory action.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0100096** — COVID-19; Wikipedia |
| Target(s) | **AAK1**; MyGene symbol AAK1, Entrez 22848, Ensembl ENSG00000115977; UniProt Q2M2I8 (AAK1_HUMAN), 961 aa; OT target ENSG00000115977; synonyms AP2-associated protein kinase 1, AAK1, KIAA1048 |
| Drug | ChEMBL CHEMBL2105759; pref_name BARICITINIB; max phase 4.0; first approval 2017; type Small molecule; ATC L04AF02; DrugBank Baricitinib; PubChem CID 44205240; formula C16H17N7O2S; MW 371.4; InChIKey XUZMWHLSFXCVMG-UHFFFAOYSA-N; UNII ISP4442I3Y |
| Selected PDB | 4WSQ, 5L4Q, 5TE0, 8GMC, 8GMD, 9F6S, 4W9X, 6VN8, 6WTO |

### Disease background

- **Open Targets description:** A disease caused by infection with severe acute respiratory syndrome coronavirus 2.
- **Therapeutic areas:** infectious disease
- **Wikipedia summary (snapshot):** Coronavirus disease 2019 (COVID-19) is a contagious disease caused by the coronavirus SARS-CoV-2. Starting in January 2020, the disease spread worldwide, resulting in the COVID-19 pandemic. Since then, it has continued to circulate globally, causing repeated waves of infection.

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

### Key references (background only; never cite as evidence)

- Baricitinib plus Remdesivir for Hospitalized Adults with Covid-19. 2021. The New England journal of medicine. Kalil AC, Patterson TF, Mehta AK, Tomashek KM, Wolfe CR, Ghazaryan V, Marconi VC, Ruiz-Palacios GM, Hsieh L, Kline S, Ta.... PMID 33306283 DOI
- Efficacy and safety of baricitinib for the treatment of hospitalised adults with COVID-19 (COV-BARRIER): a randomised, double-blind, parallel-group, placebo-controlled phase 3 trial. 2021. The Lancet. Respiratory medicine. Marconi VC, Ramanan AV, de Bono S, Kartman CE, Krishnan V, Liao R, Piruzeli MLB, Goldman JD, Alatorre-Alexander J, de Ca.... PMID 34480861 DOI00331-3)
- Baricitinib as potential treatment for 2019-nCoV acute respiratory disease. 2020. Lancet (London, England). Richardson P, Griffin I, Tucker C, Smith D, Oechsle O, Phelan A, Rawling M, Savory E, Stebbing J.. PMID 32032529 DOI30304-4)
- Mechanism of baricitinib supports artificial intelligence-predicted testing in COVID-19 patients. 2020. EMBO molecular medicine. Stebbing J, Krishnan V, de Bono S, Ottaviani S, Casalini G, Richardson PJ, Monteil V, Lauschke VM, Mirazimi A, Youhanna.... PMID 32473600 DOI
- Numb-associated kinases are required for SARS-CoV-2 infection and are cellular targets for antiviral strategies. 2022. Antiviral research. Karim M, Saul S, Ghita L, Sahoo MK, Ye C, Bhalla N, Lo CW, Jin J, Park JG, Martinez-Gualda B, East MP, Johnson GL, Pinsk.... PMID 35738348 DOI

# Task 28 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 28 — hereditary angioedema → KLKB1 → lanadelumab

**Category:** Approved KLKB1 monoclonal antibody (hereditary angioedema prophylaxis)
**Indication status:** Lanadelumab (Takhzyro) FDA approved 2018 for prophylaxis to prevent hereditary angioedema attacks in patients >=12 years (later >=2 years)
**Disease→target grade:** STRONG
**Target→drug grade:** STRONG
**One-line assessment:** Hereditary angioedema with C1-inhibitor deficiency is driven by uncontrolled plasma kallikrein activity and bradykinin production; lanadelumab directly inhibits active plasma kallikrein and reduces attack frequency, with genetic (SERPING1) and pharmacologic validation.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0019623** — hereditary angioedema; Wikipedia |
| Target(s) | **KLKB1**; MyGene symbol KLKB1, Entrez 3818, Ensembl ENSG00000164344; UniProt P03952 (KLKB1_HUMAN), 638 aa; OT target ENSG00000164344; synonyms Plasma kallikrein, Plasma kallikrein heavy chain, Plasma kallikrein light chain |
| Drug | ChEMBL CHEMBL3545189; pref_name LANADELUMAB; max phase 4.0; first approval 2018; type Antibody; ATC B06AC05 |
| Selected PDB | 10KZ, 10LR, 10MV, 10MW, 10QS, 2ANW |

### Disease background

- **Open Targets description:** Hereditary angioedema (HAE) is a genetic disease characterized by the occurrence of transitory and recurrent subcutaneous and/or submucosal edemas resulting in swelling and/or abdominal pain.
- **Therapeutic areas:** integumentary system disorder, genetic, familial or congenital disease, cardiovascular disorder, phenotype
- **Wikipedia summary (snapshot):** Hereditary angioedema (HAE) is a rare disease that results in recurrent attacks of severe swelling. HAE affects approximately 1 in 50,000 people. The condition is typically first noticed in childhood.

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

### Key references (background only; never cite as evidence)

- Effect of Lanadelumab Compared With Placebo on Prevention of Hereditary Angioedema Attacks: A Randomized Clinical Trial. 2018. JAMA. Banerji A, Riedl MA, Bernstein JA, Cicardi M, Longhurst HJ, Zuraw BL, Busse PJ, Anderson J, Magerl M, Martinez-Saguer I,.... PMID 30480729 DOI
- Long-term prevention of hereditary angioedema attacks with lanadelumab: The HELP OLE Study. 2022. Allergy. Banerji A, Bernstein JA, Johnston DT, Lumry WR, Magerl M, Maurer M, Martinez-Saguer I, Zanichelli A, Hao J, Inhaber N, Y.... PMID 34287942 DOI
- CRISPR-Cas9 In Vivo Gene Editing of <i>KLKB1</i> for Hereditary Angioedema. 2024. The New England journal of medicine. Longhurst HJ, Lindsay K, Petersen RS, Fijen LM, Gurugama P, Maag D, Butler JS, Shah MY, Golden A, Xu Y, Boiselle C, Voge.... PMID 38294975 DOI
- CRISPR-Based Therapy for Hereditary Angioedema. 2025. The New England journal of medicine. Cohn DM, Gurugama P, Magerl M, Katelaris CH, Launay D, Bouillet L, Petersen RS, Lindsay K, Aygören-Pürsün E, Maag D, But.... PMID 39445704 DOI

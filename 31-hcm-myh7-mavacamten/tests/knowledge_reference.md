# Task 31 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 31 — hypertrophic cardiomyopathy → MYH7 → mavacamten

**Category:** Approved cardiac myosin inhibitor (obstructive hypertrophic cardiomyopathy)
**Indication status:** Mavacamten (Camzyos) FDA approved 2022 for adults with symptomatic obstructive HCM (NYHA class II-III) to improve functional capacity and symptoms; REMS required
**Disease→target grade:** STRONG
**Target→drug grade:** STRONG
**One-line assessment:** Sarcomeric HCM, frequently caused by MYH7 or MYBPC3 variants, involves hypercontractile beta-cardiac myosin and dynamic LVOT obstruction; mavacamten directly inhibits cardiac myosin ATPase, reducing hypercontractility and obstruction with phase 3 validation.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0005045** — hypertrophic cardiomyopathy; Wikipedia |
| Target(s) | **MYH7**; MyGene symbol MYH7, Entrez 4625, Ensembl ENSG00000092054; UniProt P12883 (MYH7_HUMAN), 1935 aa; OT target ENSG00000092054; synonyms Myosin-7, MyHC-slow, MyHC-beta |
| Drug | ChEMBL CHEMBL4297517; pref_name MAVACAMTEN; max phase 4.0; first approval 2022; type Small molecule; ATC C01EB24; DrugBank Mavacamten; PubChem CID 117761397; formula C15H19N3O2; MW 273.33; InChIKey RLCLASQCAPXVLM-NSHDSACASA-N; UNII QX45B99R3J |
| Selected PDB | 2FXM, 2FXO, 3DTP, 4DB1, 4P7H, 4PA0, 8QYR, 9GZ2, 8QYQ |

### Disease background

- **Open Targets description:** A condition in which the myocardium is hypertrophied without an obvious cause. The hypertrophy is generally asymmetric and may be associated with obstruction of the ventricular outflow tract.
- **Therapeutic areas:** cardiovascular disorder, musculoskeletal or connective tissue disease
- **Wikipedia summary (snapshot):** Hypertrophic cardiomyopathy is a condition in which muscle tissues of the heart become thickened without an obvious cause. The parts of the heart most commonly affected are the interventricular septum and the ventricles. This results in the heart being less able to pump blood effectively and also may cause electrical conduction problems. Specifically affected are the bundle branches that conduct impulses through the interventricular septum and into the Purkinje fibers, as these are responsible for the depolarization of contractile cells of both ventricles.

### Target biology and disease→target evidence

**Curated assessment (STRONG):** Hypertrophic cardiomyopathy is a genetic cardiomyopathy, most often autosomal dominant with mutations in sarcomere genes MYH7 and MYBPC3; MYH7 encodes beta-cardiac myosin heavy chain, and variants increase myosin ATPase/force generation or alter energetics. Open Targets HCM-MYH7 association is 0.89 (genetic_association 0.973, clinical 0.948, literature 0.926); HCM top targets include MYH7 0.91, BRAF 0.91, KRAS 0.90, RAF1 0.90, PTPN11 0.90. Human genetics and sarcomere physiology strongly establish MYH7/cardiac myosin as disease-relevant, with incomplete penetrance and genetic heterogeneity.

**MYH7**
- MyGene: myosin heavy chain 7; Entrez 4625; Ensembl ENSG00000092054; locus {"chr": "14", "end": 23436137, "ensemblgene": "ENSG00000092054", "start": 23412732, "strand": -1}; aliases CMD1S, CMH1, CMYO7A, CMYO7B, CMYP7A
- MyGene summary: Muscle myosin is a hexameric protein containing 2 heavy chain subunits, 2 alkali light chain subunits, and 2 regulatory light chain subunits. This gene encodes the beta (or slow) heavy chain subunit of cardiac myosin. It is expressed predominantly in normal human ventricle. It is also expressed in skeletal muscle tissues rich in slow-twitch type I muscle fibers. Changes in the relative abundance of this protein and the alpha (or fast) heavy subunit of cardiac myosin correlate with the contractil...
- UniProt: P12883 (MYH7_HUMAN), 1935 aa; function/topology: Myosins are actin-based motor molecules with ATPase activity essential for muscle contraction. Forms regular bipolar thick filaments that, together with actin thin filaments, constitute the fundamental contractile unit of skeletal and cardiac muscle
- UniProt PDB cross-references: 2FXM, 2FXO, 3DTP, 4DB1, 4P7H, 4PA0, 4XA1, 4XA3, 4XA4, 4XA6
- Open Targets: MYH7 (myosin heavy chain 7) — ENSG00000092054; genomic location {"chromosome": "14", "start": 23412732, "end": 23436137, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=False; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=False; SM/Druggable Family=False
- Open Targets association with **hypertrophic cardiomyopathy**: score **0.895**; datatype scores {"clinical": 0.948, "genetic_literature": 0.608, "literature": 0.926, "genetic_association": 0.973, "animal_model": 0.461}.
- Top Open Targets associated diseases: hypertrophic cardiomyopathy (0.89); congenital myopathy 7A, myosin storage, autosomal dominant (0.80); left ventricular noncompaction (0.79); MYH7-related skeletal myopathy (0.78); cardiomyopathy (0.77); hypertrophic cardiomyopathy 1 (0.76)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Mavacamten (MYK-461) is an oral allosteric inhibitor of cardiac myosin ATPase that stabilizes the super-relaxed/myosin state, reducing hypercontractility and dynamic LVOT obstruction; PDB 8QYR, 9GZ2 and 8QYQ show human beta-cardiac myosin domains complexed with mavacamten. In EXPLORER-HCM (n=251), 37% of mavacamten patients vs 17% placebo met the composite primary endpoint; post-exercise LVOT gradient decreased by 36 mm Hg (PMID 32871100). FDA approved 2022 with REMS because of systolic dysfunction/heart-failure risk requiring echocardiographic monitoring and CYP2C19/CYP3A4 interactions. Target-drug evidence is strong.

- **ChEMBL mechanism records:**
  - Cardiac myosin inhibitor — action **INHIBITOR**; target **Cardiac myosin** (CHEMBL3831286; Homo sapiens); phase 4
- **FDA label snapshot (CAMZYOS):**
  - indications_and_usage: 1 INDICATIONS AND USAGE CAMZYOS is indicated for the treatment of adults and pediatric patients weighing 30 kg or more with symptomatic obstructive hypertrophic cardiomyopathy (HCM) to improve functional capacity and symptoms . CAMZYOS is a cardiac myosin inhibitor indicated for the treatment of adults and pediatric patients weighing 30 kg or more with symptomatic obstructive hypertrophic cardiomyopathy (HCM) to improve functional capacity and symptoms. ( 1 )
  - mechanism_of_action: 12.1 Mechanism of Action Mavacamten is an allosteric and reversible inhibitor selective for cardiac myosin. Mavacamten modulates the number of myosin heads that can enter “on actin” (power-generating) states, thus reducing the probability of force-producing (systolic) and residual (diastolic) cross-bridge formation. Excess myosin actin cross-bridge formation and dysregulation of the super-relaxed state are mechanistic hallmarks of HCM. Mavacamten shifts the overall myosin population towards an energy-sparing, recruitable, super-relaxed state. In HCM patients, myosin inhibition with mavacamten...
  - boxed_warning: WARNING: RISK OF HEART FAILURE CAMZYOS reduces left ventricular ejection fraction (LVEF) and can cause heart failure due to systolic dysfunction [see Warnings and Precautions (5.1) ] . Echocardiogram assessments of LVEF are required prior to and during treatment with CAMZYOS. Initiation of CAMZYOS in patients with LVEF <55% is not recommended. Interrupt CAMZYOS if LVEF is <50% at any visit or if the patient experiences heart failure symptoms or worsening clinical status [see Dosage and Administration (2.1) and Warnings and Precautions (5.1) ] . Concomitant use of CAMZYOS with certain cytochrom...
- **PDB full-text search hits for drug name:**
  - PDB 8QYR: Beta-cardiac myosin motor domain in the pre-powerstroke state complexed to Mavacamten; resolution [1.8]
  - PDB 9GZ2: Beta-cardiac heavy meromyosin motor domain in the primed state complexed to mavacamten; resolution [2.9]
  - PDB 8QYQ: Beta-cardiac myosin S1 fragment in the pre-powerstroke state complexed to Mavacamten; resolution [2.61]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Mavacamten (Camzyos) FDA approved 2022 for adults with symptomatic obstructive HCM (NYHA class II-III) to improve functional capacity and symptoms; REMS required.
- **Trial counts (snapshot):** condition-matched=45; all-indication drug query=49; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT07103655 | PHASE4 | ENROLLING_BY_INVITATION | 132 | Hypertrophic Cardiomyopathy (HCM); mavacamten; Beta Blocker (BB) - metoprolol, bisoprolol, carvedilol | Percentage change in pressure gradient during the Valsalva maneuver |
| NCT07940777 | PHASE3 | NOT_YET_RECRUITING | 500 | Non-obstructive Hypertrophic Cardiomyopathy; Mavacamten; Placebo | Change from baseline in Peak Oxygen Consumption (pVO2) |
| NCT03470545 | PHASE3 | COMPLETED | 251 | Obstructive Hypertrophic Cardiomyopathy; mavacamten; Placebo | Percentage of Participants Achieving A Clinical Response |
| NCT05174416 | PHASE3 | COMPLETED | 81 | Obstructive Hypertrophic Cardiomyopathy; Mavacamten; Placebo | Change From Baseline to Week 30 in Valsalva Left Ventricular Outflow Tract (LVOT) Peak Gradient |

### Evidence-chain anchors for evaluation

- EXPLORER-HCM n=251: primary endpoint 45/123 (37%) vs 22/128 (17%); post-exercise LVOT gradient -36 mm Hg (PMID 32871100).
- PDB 8QYR/9GZ2/8QYQ: beta-cardiac myosin-mavacamten structures.
- Open Targets HCM-MYH7: 0.89; genetic_association 0.973; MYH7 top HCM target 0.91.
- Approval 2022; REMS for echocardiographic monitoring; CYP2C19 poor metabolizers require lower dose.
- MYH7/MYBPC3 sarcomeric genetics: PMID 28912181, 12707239; myosin super-relaxed state PMID 30104387.

### Key references (background only; never cite as evidence)

- Mavacamten for treatment of symptomatic obstructive hypertrophic cardiomyopathy (EXPLORER-HCM): a randomised, double-blind, placebo-controlled, phase 3 trial. 2020. Lancet (London, England). Olivotto I, Oreziak A, Barriales-Villa R, Abraham TP, Masri A, Garcia-Pavia P, Saberi S, Lakdawala NK, Wheeler MT, Owens.... PMID 32871100 DOI31792-x)
- Deciphering the super relaxed state of human β-cardiac myosin and the mode of action of mavacamten from myosin molecules to muscle fibers. 2018. Proceedings of the National Academy of Sciences of the Unite.... Anderson RL, Trivedi DV, Sarkar SS, Henze M, Ma W, Gong H, Rogers CS, Gorham JM, Wong FL, Morck MM, Seidman JG, Ruppel K.... PMID 30104387 DOI
- Hypertrophic Cardiomyopathy: Genetics, Pathogenesis, Clinical Manifestations, Diagnosis, and Therapy. 2017. Circulation research. Marian AJ, Braunwald E.. PMID 28912181 DOI
- Hypertrophic cardiomyopathy: distribution of disease genes, spectrum of mutations, and implications for a molecular diagnosis strategy. 2003. Circulation. Richard P, Charron P, Carrier L, Ledeuil C, Cheav T, Pichereau C, Benaiche A, Isnard R, Dubourg O, Burban M, Gueffet JP,.... PMID 12707239 DOI
- Myosin modulators: emerging approaches for the treatment of cardiomyopathies and heart failure. 2022. The Journal of clinical investigation. Day SM, Tardiff JC, Ostap EM.. PMID 35229734 DOI

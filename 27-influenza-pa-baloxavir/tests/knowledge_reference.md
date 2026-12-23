# Task 27 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 27 — influenza A/B infection → PA → baloxavir

**Category:** Approved influenza cap-dependent endonuclease inhibitor (influenza A/B)
**Indication status:** Baloxavir marboxil (Xofluza) FDA approved 2018 for acute uncomplicated influenza in patients >=12 years (later younger ages); single-dose oral
**Disease→target grade:** STRONG
**Target→drug grade:** STRONG
**One-line assessment:** The influenza PA subunit contains an essential cap-dependent endonuclease required for viral mRNA transcription; baloxavir marboxil is a prodrug whose active metabolite inhibits PA endonuclease with nanomolar potency and is clinically approved.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **EFO_0007411** — Orthomyxoviridae infectious disease; Wikipedia |
| Target(s) | **PA**; UniProt P15659 (PA_I33A0), 716 aa; viral protein (Influenza A virus PA; not a human host gene) |
| Drug | ChEMBL CHEMBL4297503; pref_name BALOXAVIR MARBOXIL; max phase 4.0; first approval 2018; type Small molecule; ATC J05AX25; DrugBank Baloxavir marboxil; PubChem CID 124081896; formula C27H23F2N3O7S; MW 571.6; InChIKey RZVPBGBYGMDSBG-GGAORHGYSA-N; UNII 505CXM6OHG |
| Selected PDB | 4IUJ, 5IEQ, 5IF2, 5IF5, 5IF7, 5IF8, 6FS8, 6FS9, 7K0W |

### Disease background

- **Open Targets description:** A (-)ssRNA virus infectious disease that results_in infection in animals and humans, has_material_basis_in Orthomyxoviridae family viruses, which are transmitted_by droplet spread of respiratory secretions or transmitted_by contaminated fomites.
- **Therapeutic areas:** infectious disease, respiratory or thoracic disease
- **Wikipedia summary (snapshot):** Influenza, commonly known as the flu, is an infectious disease caused by influenza viruses. Symptoms range from mild to severe and often include fever, runny nose, sore throat, muscle pain, headache, coughing, and fatigue. These symptoms begin one to four days after exposure to the virus and last for about two to eight days. Diarrhea and vomiting can occur, particularly in children. Influenza may progress to pneumonia from the virus or a subsequent bacterial infection. Other complications include acute respiratory distress syndrome, meningitis, encephalitis, and worsening of pre-existing health problems such as asthma and cardiovascular disease.

### Target biology and disease→target evidence

**Curated assessment (STRONG):** Influenza A and B are enveloped RNA viruses whose PA subunit carries the cap-dependent endonuclease activity required for 'cap-snatching' and viral mRNA synthesis. The target is a viral enzyme (Influenza A PA, UniProt P15659; Influenza B PA) rather than a human gene; Open Targets disease ontology term is Orthomyxoviridae infectious disease (EFO_0007411) and no human OT target association applies. Human clinical and virological evidence establish PA endonuclease as essential, so disease-target evidence is strong.

**PA**
- UniProt: P15659 (PA_I33A0), 716 aa; function/topology: Plays an essential role in viral RNA transcription and replication by forming the heterotrimeric polymerase complex together with PB1 and PB2 subunits. The complex transcribes viral mRNAs by using a unique mechanism called cap-snatching. It consists in the hijacking and cleavage of host capped pre-mRNAs. These short capped RNAs are then used as primers for viral mRNAs. The PB2 subunit is responsible for the binding of the 5' cap of cellular pre-mRNAs which are subsequently cleaved after 10-13 nucleotides by the PA subunit that carries the endonuclease activity
- UniProt PDB cross-references: 4IUJ, 5IEQ, 5IF2, 5IF5, 5IF7, 5IF8, 5IFB, 5IFC, 5IFD, 5V0U
- Open Targets: viral PA protein is not a human Open Targets target; the disease ontology term is Orthomyxoviridae infectious disease.

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Baloxavir marboxil is an oral prodrug hydrolyzed to baloxavir acid, which chelates the two-metal active site of PA endonuclease and inhibits viral replication; ChEMBL mechanism: polymerase acidic protein inhibitor, with selectivity comment IC50 1.4-3.1 nM against influenza A and 4.5-8.9 nM against influenza B. PDB 6FS8/6FS9 (influenza B endonuclease with baloxavir, including I38T) and 7K0W (H1N1 PA endonuclease) define binding. CAPSTONE-1/-2 trials established clinical efficacy (PMID 30184455); FDA approval 2018. Key caveat: PA I38T/M variants reduce susceptibility and emerge more frequently than with oseltamivir (PMID 29941893).

- **ChEMBL mechanism records:**
  - Polymerase acidic protein inhibitor — action **INHIBITOR**; target **Polymerase acidic protein** (CHEMBL1169598; Influenza A virus (A/Puerto Rico/8/1934(H1N1))); phase 4; comment: Inhibits viral replication. PA is one component of the viral RNA polymerase complex.; selectivity: Higher activity against Influenza A (IC50 1.4-3.1 nM) versus Influenza B (4.5-8.9 nM). Active in cell culture against subtypes A/H1N1, A/H3N2, A/H7N9 and Type B.
  - Polymerase acidic protein inhibitor — action **INHIBITOR**; target **Polymerase acidic protein** (CHEMBL2028641; Influenza B virus (strain B/Lee/1940)); phase 4; comment: Inhibits viral replication. PA is one component of the viral RNA polymerase complex.; selectivity: Higher activity against Influenza A (IC50 1.4-3.1 nM) versus Influenza B (4.5-8.9 nM). Active in cell culture against subtypes A/H1N1, A/H3N2, A/H7N9 and Type B.
- **FDA label snapshot (Xofluza):**
  - indications_and_usage: 1 INDICATIONS AND USAGE XOFLUZA is an influenza virus polymerase acidic (PA) endonuclease inhibitor indicated for: Treatment of acute uncomplicated influenza in patients 5 years of age and older who have been symptomatic for no more than 48 hours and who are otherwise healthy or at high risk of developing influenza-related complications . ( 1.1 ) Post-exposure prophylaxis of influenza in patients 5 years of age and older following contact with an individual who has influenza. ( 1.2 ) Limitations of Use Influenza viruses change over time, and factors such as the virus type or subtype, emergence...
  - mechanism_of_action: 12.1 Mechanism of Action Baloxavir marboxil is an antiviral drug with activity against influenza virus [see Microbiology (12.4) ].
- **PDB full-text search hits for drug name:**
  - PDB 6FS8: Influenza B/Memphis/13/03 endonuclease with bound inhibitor, baloxavir acid (BXA); resolution [1.8]
  - PDB 6FS9: Influenza B/Memphis/13/03 endonuclease with I38T mutation with bound inhibitor, baloxavir acid (BXA); resolution [2.28]
  - PDB 7K0W: The crystal structure of the 2009/H1N1/California PA endonuclease (construct with truncated loop 51-72) in complex with Baloxavir acid; resolution [2.09]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Baloxavir marboxil (Xofluza) FDA approved 2018 for acute uncomplicated influenza in patients >=12 years (later younger ages); single-dose oral.
- **Trial counts (snapshot):** condition-matched=27; all-indication drug query=28; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT04141917 | PHASE4 | TERMINATED | 1618 | Influenza, Respiratory Viral Infection; Point-of-care molecular testing and treatment of influenza | Number of Participants With Cases of Influenza in Shelters During the Intervention Period Compared to the Cont... |
| NCT03969212 | PHASE3 | COMPLETED | 4138 | Influenza; Baloxavir Marboxil; Placebo | Percentage of HHCs With Virological Influenza Transmission by Day 5 |
| NCT02949011 | PHASE3 | COMPLETED | 2184 | Influenza; Baloxavir Marboxil; Placebo to Baloxavir Marboxil | Time to Improvement of Influenza Symptoms |
| NCT02954354 | PHASE3 | COMPLETED | 1436 | Influenza; Baloxavir Marboxil; Placebo to Baloxavir Marboxil | Time to Alleviation of Symptoms in Participants Randomized to Baloxavir or Placebo |

### Evidence-chain anchors for evaluation

- ChEMBL mechanism: polymerase acidic protein inhibitor; IC50 1.4-3.1 nM (influenza A) and 4.5-8.9 nM (influenza B) (mechanism selectivity comment).
- PDB 6FS8/6FS9: influenza B endonuclease with baloxavir acid; 7K0W influenza A PA endonuclease.
- CAPSTONE-1 (PMID 30184455): baloxavir marboxil for uncomplicated influenza in adults/adolescents; approval 2018.
- Resistance: PA I38T (PMID 29941893); active metabolite is baloxavir acid.
- Trials: 27 condition-matched influenza trials; 28 all-indication.

### Key references (background only; never cite as evidence)

- Baloxavir Marboxil for Uncomplicated Influenza in Adults and Adolescents. 2018. The New England journal of medicine. Hayden FG, Sugaya N, Hirotsu N, Lee N, de Jong MD, Hurt AC, Ishida T, Sekino H, Yamada K, Portsmouth S, Kawaguchi K, Shi.... PMID 30184455 DOI
- Characterization of influenza virus variants induced by treatment with the endonuclease inhibitor baloxavir marboxil. 2018. Scientific reports. Omoto S, Speranzini V, Hashimoto T, Noshi T, Yamaguchi H, Kawai M, Kawaguchi K, Uehara T, Shishido T, Naito A, Cusack S.. PMID 29941893 DOI
- In vitro characterization of baloxavir acid, a first-in-class cap-dependent endonuclease inhibitor of the influenza virus polymerase PA subunit. 2018. Antiviral research. Noshi T, Kitano M, Taniguchi K, Yamamoto A, Omoto S, Baba K, Hashimoto T, Ishida K, Kushima Y, Hattori K, Kawai M, Yoshi.... PMID 30316915 DOI
- Structure of influenza A polymerase bound to the viral RNA promoter. 2014. Nature. Pflug A, Guilligay D, Reich S, Reich S, Cusack S.. PMID 25409142 DOI
- Structural analysis of specific metal chelating inhibitor binding to the endonuclease domain of influenza pH1N1 (2009) polymerase. 2012. PLoS pathogens. Kowalinski E, Zubieta C, Wolkerstorfer A, Szolar OH, Ruigrok RW, Cusack S.. PMID 22876177 DOI

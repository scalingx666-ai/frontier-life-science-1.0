# Task 29 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 29 — atherosclerotic cardiovascular disease → ACLY → bempedoic acid

**Category:** Approved ACLY inhibitor (ASCVD risk reduction / LDL-C lowering)
**Indication status:** Bempedoic acid (Nexletol) FDA approved 2020 for LDL-C lowering; also combination with ezetimibe (Nexlizet); CLEAR Outcomes demonstrated MACE reduction in statin-intolerant patients
**Disease→target grade:** STRONG
**Target→drug grade:** STRONG
**One-line assessment:** ACLY acts upstream of HMGCR in cholesterol biosynthesis and human Mendelian randomization supports ACLY inhibition for cardiovascular risk; bempedoic acid is a liver-activated ACLY inhibitor with phase 3 MACE reduction in statin-intolerant patients.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0005311** — atherosclerosis; Wikipedia |
| Target(s) | **ACLY**; MyGene symbol ACLY, Entrez 47, Ensembl ENSG00000131473; UniProt P53396 (ACLY_HUMAN), 1101 aa; OT target ENSG00000131473; synonyms ATP-citrate synthase, ACL, ACLY |
| Drug | ChEMBL CHEMBL3545313; pref_name BEMPEDOIC ACID; max phase 4.0; first approval 2020; type Small molecule; ATC C10AX15; DrugBank Bempedoic acid; PubChem CID 10472693; formula C19H36O5; MW 344.5; InChIKey HYHMLYSLQUKXKP-UHFFFAOYSA-N; UNII 1EJ6Z6Q368 |
| Selected PDB | 3MWD, 3MWE, 3PFF, 5TDE, 5TDF, 5TDM, 9T5S, 8AXW, 7DFZ |

### Disease background

- **Open Targets description:** A disease characterized by the build-up of fatty material and calcium deposition in the arterial wall resulting in partial or complete occlusion of the arterial lumen.
- **Therapeutic areas:** cardiovascular disorder
- **Wikipedia summary (snapshot):** Atherosclerosis is a pattern of the disease arteriosclerosis, characterized by the development of atheromatous plaques in the walls of arteries. This is a chronic inflammatory disease involving many different cell types and is driven by elevated blood levels of cholesterol, primarily LDL. These lesions lead to narrowing of the arteries.

### Target biology and disease→target evidence

**Curated assessment (STRONG):** ATP citrate lyase (ACLY) converts citrate and CoA to acetyl-CoA, an upstream step in cholesterol biosynthesis; Open Targets atherosclerosis-ACLY association is 0.47 (clinical 0.760, literature 0.257), lower than LDLR/PCSK9/ABCG8/APOE/HMGCR (0.59-0.69) because the target is upstream and drugs act in liver. A Mendelian randomization study in 654,783 participants showed an ACLY genetic score associated with LDL-C and cardiovascular events (OR 0.823 per 10 mg/dL LDL decrease, 95% CI 0.78-0.87; PMID 30865797), comparable to HMGCR; strong human genetic support.

**ACLY**
- MyGene: ATP citrate lyase; Entrez 47; Ensembl ENSG00000131473; locus {"chr": "17", "end": 41930551, "ensemblgene": "ENSG00000131473", "start": 41866916, "strand": -1}; aliases ACL, ATPCL, CLATP
- MyGene summary: ATP citrate lyase is the primary enzyme responsible for the synthesis of cytosolic acetyl-CoA in many tissues. The enzyme is a tetramer (relative molecular weight approximately 440,000) of apparently identical subunits. It catalyzes the formation of acetyl-CoA and oxaloacetate from citrate and CoA with a concomitant hydrolysis of ATP to ADP and phosphate. The product, acetyl-CoA, serves several important biosynthetic pathways, including lipogenesis and cholesterogenesis. In nervous tissue, ATP c...
- UniProt: P53396 (ACLY_HUMAN), 1101 aa; function/topology: Catalyzes the cleavage of citrate into oxaloacetate and acetyl-CoA, the latter serving as common substrate in multiple biochemical reactions in protein, carbohydrate and lipid metabolism
- UniProt PDB cross-references: 3MWD, 3MWE, 3PFF, 5TDE, 5TDF, 5TDM, 5TDZ, 5TE1, 5TEQ, 5TES
- Open Targets: ACLY (ATP citrate lyase) — ENSG00000131473; genomic location {"chromosome": "17", "start": 41866916, "end": 41930551, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=True; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **atherosclerosis**: score **0.470**; datatype scores {"literature": 0.257, "clinical": 0.76}.
- Top Open Targets associated diseases: familial hypercholesterolemia (0.53); Hypercholesterolemia (0.53); atherosclerosis (0.47); inherited lipid metabolism disorder (0.47); cardiovascular disorder (0.45); coronary artery disorder (0.37)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Bempedoic acid is a prodrug activated by acyl-CoA synthetase very-long-chain family member 1 (ACSVL1), which is expressed mainly in liver; active bempedoate inhibits ACLY, reducing hepatic cholesterol synthesis and upregulating LDL receptors. It lowers LDL-C ~21% in the CLEAR trial (mean baseline 139 mg/dL; difference -29.2 mg/dL at 6 months), and CLEAR Outcomes (n=13,970 statin-intolerant patients) reduced four-component MACE 11.7% vs 13.3% (HR 0.87, 95% CI 0.79-0.96) (PMID 36876740). Approved 2020; ChEMBL mechanism: ATP-citrate synthase inhibitor. Caveats: gout, cholelithiasis, tendon rupture, higher risk with simvastatin; LDL reduction evidence from Mendelian randomization and trials is strong.

- **ChEMBL mechanism records:**
  - ATP-citrate synthase inhibitor — action **INHIBITOR**; target **ATP-citrate synthase** (CHEMBL3720; Homo sapiens); phase 4; comment: Bempedoic acid is activated to a CoA-ester that inhibits ACL. ACL is upstream of HMG-CoA, an enzyme involved in the cholesterol biosynthesis pathway. Overall, bempedoic acid lowers low-density lipoprotein cholesterol by...
- **FDA label snapshot (Nexletol):**
  - indications_and_usage: 1 INDICATIONS AND USAGE NEXLETOL is indicated: to reduce the risk of major adverse cardiovascular events (cardiovascular death, myocardial infarction, stroke, or coronary revascularization) in adults at increased risk for these events who are unable to take recommended statin therapy (including those not taking a statin). as an adjunct to diet and exercise, in combination with other low-density lipoprotein cholesterol (LDL-C) lowering therapies, or alone when concomitant LDL-C lowering therapy is not possible, to reduce LDL-C in adults with hypercholesterolemia, including heterozygous familial...
  - mechanism_of_action: 12.1 Mechanism of Action Bempedoic acid is an adenosine triphosphate-citrate lyase (ACL) inhibitor that lowers LDL-C by inhibition of cholesterol synthesis in the liver. ACL is an enzyme upstream of 3-hydroxy-3-methyl-glutaryl-coenzyme A (HMG-CoA) reductase in the cholesterol biosynthesis pathway. Bempedoic acid and its active metabolite, ESP15228, require coenzyme A (CoA) activation by very long-chain acyl-CoA synthetase 1 (ACSVL1) to ETC-1002-CoA and ESP15228-CoA, respectively. ACSVL1 is expressed primarily in the liver. Inhibition of ACL by ETC-1002-CoA results in decreased cholesterol synt...
- **PDB full-text search hits for drug name:**
  - PDB 9T5S: Crystal structure of human PPARalpha in complex with co-activator PGC-1 alpha peptide and bempedoic acid; resolution [1.74]
  - PDB 8AXW: The structure of mouse AsterC (GramD1c) with Ezetimibe; resolution [1.6]
  - PDB 7DFZ: Cryo_EM structure of delta N-NPC1L1-EZE; resolution [3.58]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Bempedoic acid (Nexletol) FDA approved 2020 for LDL-C lowering; also combination with ezetimibe (Nexlizet); CLEAR Outcomes demonstrated MACE reduction in statin-intolerant patients.
- **Trial counts (snapshot):** condition-matched=31; all-indication drug query=58; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT03001076 | PHASE3 | COMPLETED | 269 | Hypercholesterolemia, Atherosclerosis, Statin Adverse Reaction; Bempedoic acid; Ezetimibe | Percent Change From Baseline to Week 12 in Low-Density Lipoprotein Cholesterol (LDL-C) |
| NCT06501443 | PHASE4 | RECRUITING | 520 | Hypercholesterolaemia; Usual care; KJX839 | Change in LDL-C from baseline to 330 days |
| NCT06431763 | PHASE4 | COMPLETED | 402 | Hypercholesterolemia; Inclisiran sodium; BPA | Percent change from baseline in LDL-C levels |
| NCT06925100 | PHASE4 | COMPLETED | 180 | Primary Hypercholesterolemia or Mixed Hyperlipidemia; Bempedoic acid 180 mg tablet | Percentage change from baseline in LDL-C level at Week 12 |

### Evidence-chain anchors for evaluation

- CLEAR Outcomes n=13,970: MACE 11.7% vs 13.3%, HR 0.87 (0.79-0.96); LDL difference -29.2 mg/dL (21.1 percentage points) (PMID 36876740).
- ACLY Mendelian randomization: OR 0.823 (0.78-0.87) per 10 mg/dL LDL reduction (PMID 30865797).
- Approval 2020; ChEMBL mechanism = ATP-citrate synthase inhibitor (CHEMBL3720).
- Open Targets atherosclerosis-ACLY 0.47 (clinical 0.760); LDLR/PCSK9/HMGCR are top lipid targets.
- Safety: gout, cholelithiasis, tendon rupture; bempedoic acid is a liver prodrug requiring ACSVL1 activation.

### Key references (background only; never cite as evidence)

- Mendelian Randomization Study of &lt;i&gt;ACLY&lt;/i&gt; and Cardiovascular Disease. 2019. The New England journal of medicine. Ference BA, Ray KK, Catapano AL, Ference TB, Burgess S, Neff DR, Oliver-Williams C, Wood AM, Butterworth AS, Di Angelant.... PMID 30865797 DOI
- Bempedoic Acid and Cardiovascular Outcomes in Statin-Intolerant Patients. 2023. The New England journal of medicine. Nissen SE, Lincoff AM, Brennan D, Ray KK, Mason D, Kastelein JJP, Thompson PD, Libby P, Cho L, Plutzky J, Bays HE, Moria.... PMID 36876740 DOI
- Safety and Efficacy of Bempedoic Acid to Reduce LDL Cholesterol. 2019. The New England journal of medicine. Ray KK, Bays HE, Catapano AL, Lalwani ND, Bloedon LT, Sterling LR, Robinson PL, Ballantyne CM, CLEAR Harmony Trial.. PMID 30865796 DOI
- ATP-citrate lyase (ACLY) in lipid metabolism and atherosclerosis: An updated review. 2020. Progress in lipid research. Feng X, Zhang L, Xu S, Shen AZ.. PMID 31499095 DOI
- ATP-citrate lyase: genetics, molecular biology and therapeutic target for dyslipidemia. 2017. Current opinion in lipidology. Burke AC, Huff MW.. PMID 28059952 DOI

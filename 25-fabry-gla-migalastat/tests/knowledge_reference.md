# Task 25 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 25 — Fabry disease → GLA → migalastat

**Category:** Approved pharmacological chaperone (Fabry disease; amenable GLA variants only)
**Indication status:** Migalastat (Galafold) approved 2016 EU/2018 US for Fabry disease patients with amenable GLA variants
**Disease→target grade:** STRONG
**Target→drug grade:** STRONG
**One-line assessment:** GLA mutations cause X-linked lysosomal alpha-galactosidase A deficiency and Fabry disease; migalastat is an oral pharmacological chaperone that stabilizes specific amenable mutant enzymes, with phase 3 noninferiority vs enzyme replacement and a mandatory amenability assay.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0010526** — Fabry disease; Wikipedia |
| Target(s) | **GLA**; MyGene symbol GLA, Entrez 2717, Ensembl ENSG00000102393; UniProt Q9UHE5 (NAT8_HUMAN), 227 aa; OT target ENSG00000102393; synonyms Alpha-galactosidase A, GLA, GALA |
| Drug | ChEMBL CHEMBL110458; pref_name MIGALASTAT; max phase 4.0; first approval 2016; type Small molecule; ATC A16AX14; DrugBank Migalastat; PubChem CID 176077; formula C6H13NO4; MW 163.17; InChIKey LXBIFEVIBLOUGU-DPYQTVNSSA-N; UNII C4XNY919FW |
| Selected PDB | 6EUH, 4CU8, 4D1J |

### Disease background

- **Open Targets description:** Fabry disease (FD) is a progressive, inherited, multisystemic lysosomal storage disease characterized by specific neurological, cutaneous, renal, cardiovascular, cochleo-vestibular and cerebrovascular manifestations.
- **Therapeutic areas:** genetic, familial or congenital disease, nutritional or metabolic disease, phenotype
- **Wikipedia summary (snapshot):** Fabry disease, also known as Anderson–Fabry disease, is a rare genetic disorder that can affect many parts of the body, including the kidneys, heart, brain, and skin. Fabry disease is one of a group of conditions known as lysosomal storage diseases. The genetic mutation that causes Fabry disease interferes with the function of an enzyme that processes biomolecules known as sphingolipids, leading to these substances building up in the walls of blood vessels and other organs. It is inherited in an X-linked manner.

### Target biology and disease→target evidence

**Curated assessment (STRONG):** Fabry disease is an X-linked lysosomal storage disorder caused by pathogenic GLA variants leading to alpha-galactosidase A deficiency and accumulation of globotriaosylceramide (Gb3) in kidney, heart, skin and nervous system. Open Targets Fabry disease-GLA association is 0.89 (genetic_association 0.956, clinical 0.941, genetic_literature 0.869), with GLA by far the top target; human genetics and enzyme deficiency are definitive.

**GLA**
- MyGene: galactosidase alpha; Entrez 2717; Ensembl ENSG00000102393; locus {"chr": "X", "end": 101408012, "ensemblgene": "ENSG00000102393", "start": 101393273, "strand": -1}; aliases n/a
- MyGene summary: This gene encodes a homodimeric glycoprotein that hydrolyses the terminal alpha-galactosyl moieties from glycolipids and glycoproteins. This enzyme predominantly hydrolyzes ceramide trihexoside, and it can catalyze the hydrolysis of melibiose into galactose and glucose. A variety of mutations in this gene affect the synthesis, processing, and stability of this enzyme, which causes Fabry disease, a rare lysosomal storage disorder that results from a failure to catabolize alpha-D-galactosyl glycol...
- UniProt: Q9UHE5 (NAT8_HUMAN), 227 aa; function/topology: Endoplasmic reticulum (ER)-membrane-bound lysine N-acetyltransferase catalyzing the N6-acetylation of lysine residues in the lumen of the ER in various proteins, including PROM1 and BACE1, using acetyl-CoA as acetyl donor (PubMed:19011241, PubMed:22267734, PubMed:24556617, PubMed:31945187). Thereby, may regulate apoptosis through the acetylation and the regulation of the expression of PROM1 (PubMed:24556617). May also regulate amyloid beta-peptide secretion through acetylation of BACE1 and the regulation of its expression in neurons (PubMed:19011241). N(6)-lysine acetylation in the ER maintains protein homeostasis and regulates reticulophagy (By similarity). Alternatively, acetylates the free alpha-amino group of cysteine S-conjugates to form mercapturic acids (PubMed:20392701). This is the final step in a major route for detoxification of a wide variety of reactive electrophiles which s...
- Open Targets: GLA (galactosidase alpha) — ENSG00000102393; genomic location {"chromosome": "X", "start": 101393273, "end": 101408012, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=True; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **Fabry disease**: score **0.894**; datatype scores {"literature": 0.689, "genetic_association": 0.956, "clinical": 0.941, "genetic_literature": 0.869}.
- Top Open Targets associated diseases: Fabry disease (0.89); cardiomyopathy (0.60); Abnormality of the cardiovascular system (0.56); hypertrophic cardiomyopathy (0.51); kidney failure (0.46); familial hypertrophic cardiomyopathy (0.44)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Migalastat is an oral small-molecule pharmacological chaperone that binds the active site of amenable mutant alpha-galactosidase A, stabilizing folding and trafficking to lysosomes; it is approved for Fabry patients with amenable variants defined by an in vitro assay. Phase 3 ATTRACT showed efficacy comparable to enzyme replacement therapy over 18 months in amenable patients (PMID 27834756), and the initial randomized study showed reduced Gb3 inclusions (PMID 27509102). Key caveats: only amenable missense variants respond (not all Fabry patients), amenability assay required, and long-term hard-outcome data are limited compared with ERT.

- **ChEMBL mechanism records:**
  - Alpha-galactosidase A stabiliser — action **STABILISER**; target **Alpha-galactosidase A** (CHEMBL2524; Homo sapiens); phase 4; comment: Migalastat binds to the active site of alpha-galactosidase A, deficient in Fabry disease, stabilising the protein or protein variant enabling trafficking to the lysosome and enzyme activity.; selectivity: Binds alpha-galactosidase A and variants.
- **FDA label snapshot (Galafold):**
  - indications_and_usage: 1 INDICATIONS AND USAGE GALAFOLD is indicated for the treatment of adults with a confirmed diagnosis of Fabry disease and an amenable galactosidase alpha gene ( GLA ) variant based on in vitro assay data [see Dosage and Administration (2.1) and Clinical Pharmacology (12.1) ] . This indication is approved under accelerated approval based on reduction in kidney interstitial capillary cell globotriaosylceramide (KIC GL-3) substrate [see Clinical Studies (14) ] . Continued approval for this indication may be contingent upon verification and description of clinical benefit in confirmatory trials. G...
  - mechanism_of_action: 12.1 Mechanism of Action Migalastat is a pharmacological chaperone that reversibly binds to the active site of the alpha-galactosidase A (alpha-Gal A) protein (encoded by the galactosidase alpha gene, GLA ), which is deficient in Fabry disease. This binding stabilizes alpha-Gal A allowing its trafficking from the endoplasmic reticulum into the lysosome where it exerts its action. In the lysosome, at a lower pH and at a higher concentration of relevant substrates, migalastat dissociates from alpha-Gal A allowing it to break down the glycosphingolipids globotriaosylceramide (GL-3) and globotriao...
- **PDB full-text search hits for drug name:**
  - PDB 6EUH: The GH43, Beta 1,3 Galactosidase, BT3683 with galactodeoxynojirimycin; resolution [2.0]
  - PDB 4CU8: Unravelling the multiple functions of the architecturally intricate Streptococcus pneumoniae beta-galactosidase, BgaA; resolution [2.5]
  - PDB 4D1J: The structure of the GH35 beta-galactosidase Bgl35A from Cellvibrio japonicas in complex with 1-Deoxygalactonojirimycin; resolution [1.8]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Migalastat (Galafold) approved 2016 EU/2018 US for Fabry disease patients with amenable GLA variants.
- **Trial counts (snapshot):** condition-matched=35; all-indication drug query=39; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT03737214 | PHASE3 | COMPLETED | 107 | Fabry Disease; Lucerastat | Treatment-emergent adverse events (AEs) |
| NCT01458119 | PHASE3 | TERMINATED | 85 | Fabry Disease; migalastat hydrochloride | Number Of Participants Experiencing Treatment-emergent Adverse Events (TEAEs) |
| NCT02194985 | PHASE3 | COMPLETED | 84 | Fabry Disease; migalastat HCl 150 mg | Number Of Participants Experiencing Adverse Events (AEs) |
| NCT01218659 | PHASE3 | COMPLETED | 68 | Fabry Disease; migalastat hydrochloride; agalsidase | Annualized Rate Of Change From Baseline To Month 18 In Measured Glomerular Filtration Rate |

### Evidence-chain anchors for evaluation

- Approval 2016/2018; ChEMBL mechanism = alpha-galactosidase A stabiliser (CHEMBL2524); max phase 4.
- Open Targets Fabry disease-GLA: 0.89; genetic_association 0.956; clinical 0.941.
- ATTRACT phase 3 (PMID 27834756) and stage 1 trial (PMID 27509102); amenability assay PMID 27657681.
- Only amenable GLA variants respond; ~30-50% of missense variants depending on assay; label requires assay.
- PDB: GLA structures and variants (UniProt P06280 cross-references); clinical review PMID 30875019.

### Key references (background only; never cite as evidence)

- Treatment of Fabry's Disease with the Pharmacologic Chaperone Migalastat. 2016. The New England journal of medicine. Germain DP, Hughes DA, Nicholls K, Bichet DG, Giugliani R, Wilcox WR, Feliciani C, Shankar SP, Ezgu F, Amartino H, Bratk.... PMID 27509102 DOI
- Oral pharmacological chaperone migalastat compared with enzyme replacement therapy in Fabry disease: 18-month results from the randomised phase III ATTRACT study. 2017. Journal of medical genetics. Hughes DA, Nicholls K, Shankar SP, Sunder-Plassmann G, Koeller D, Nedd K, Vockley G, Hamazaki T, Lachmann R, Ohashi T, O.... PMID 27834756 DOI
- The validation of pharmacogenetics for the identification of Fabry patients to be treated with migalastat. 2017. Genetics in medicine : official journal of the American Coll.... Benjamin ER, Della Valle MC, Wu X, Katz E, Pruthi F, Bond S, Bronfin B, Williams H, Yu J, Bichet DG, Germain DP, Giuglia.... PMID 27657681 DOI
- Migalastat: A Review in Fabry Disease. 2019. Drugs. McCafferty EH, Scott LJ.. PMID 30875019 DOI
- Fabry disease revisited: Management and treatment recommendations for adult patients. 2018. Molecular genetics and metabolism. Ortiz A, Germain DP, Desnick RJ, Politei J, Mauer M, Burlina A, Eng C, Hopkin RJ, Laney D, Linhart A, Waldek S, Wallace.... PMID 29530533 DOI
- A systematic review on screening for Fabry disease: prevalence of individuals with genetic variants of unknown significance. 2014. Journal of medical genetics. van der Tol L, Smid BE, Poorthuis BJ, Biegstraaten M, Deprez RH, Linthorst GE, Hollak CE.. PMID 23922385 DOI

# Task 11 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 11 — cystic fibrosis → CFTR → ivacaftor

**Category:** Variant-specific negative pharmacology: CFTR p.Phe312del with ivacaftor
**Indication status:** Ivacaftor approved 2012 for cystic fibrosis patients with responsive CFTR mutations; p.Phe312del showed negligible response in functional study, so the variant-specific target-drug claim is not supported
**Disease→target grade:** STRONG
**Target→drug grade:** UNSUPPORTED
**One-line assessment:** CFTR is unequivocally the cystic fibrosis gene, but the specific p.Phe312del variant has function inconsistent with the clinical phenotype and negligible ivacaftor response in experimental assays; potentiator mechanism does not imply responsiveness for every CFTR variant.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0009061** — cystic fibrosis; Wikipedia |
| Target(s) | **CFTR**; MyGene symbol CFTR, Entrez 1080, Ensembl ENSG00000001626; UniProt P13569 (CFTR_HUMAN), 1480 aa; OT target ENSG00000001626; synonyms Cystic fibrosis transmembrane conductance regulator, CFTR, ABCC7 |
| Drug | ChEMBL CHEMBL2010601; pref_name IVACAFTOR; max phase 4.0; first approval 2012; type Small molecule; ATC R07AX02; DrugBank Ivacaftor; PubChem CID 16220172; formula C24H28N2O3; MW 392.5; InChIKey PURKAOJPTOLRMP-UHFFFAOYSA-N; UNII 1Y740ILL1Z |
| Selected PDB | 1XMI, 1XMJ, 2BBO, 2BBS, 2BBT, 2LOB, 7OTG, 6O2P, 8EIQ |

### Disease background

- **Open Targets description:** Autosomal recessive disorder caused by pathogenic variants in the CFTR gene (cystic fibrosis transmembrane conductance regulator), which encodes a chloride and bicarbonate channel expressed in epithelial cells, and follow the diagnosis criteria. Diagnosis requires evidence of CFTR dysfunction, defined as a sweat chloride concentration of 60 mmol/L or greater, or identification of two CF-causing CFTR pathogenic variants, or an abnormal nasal potential difference measurement. CF is a progressive, multi-organ disease characterized by chronic obstructive lung disease with recurrent infections, exocrine pancreatic insufficiency, intestinal obstruction (including meconium ileus in neonates), male infertility due to obstructive azoospermia, hepatobiliary complications, and elevated sweat chloride concentrations.
- **Therapeutic areas:** respiratory or thoracic disease, genetic, familial or congenital disease
- **Wikipedia summary (snapshot):** Cystic fibrosis (CF) is a genetic disorder inherited in an autosomal recessive manner that impairs the normal clearance of mucus from the lungs, which facilitates the colonization and infection of the lungs by bacteria, notably Pseudomonas aeruginosa and Staphylococcus aureus. CF is a rare genetic disorder that affects mostly the lungs, but also the pancreas, liver, kidneys, and intestine. The hallmark feature of CF is the accumulation of thick mucus in different organs. Long-term issues include difficulty breathing and coughing up mucus as a result of frequent lung infections. Other signs and symptoms may include sinus infections, poor growth, fatty stool, clubbing of the fingers and toes, and infertility in most males. Different people may have different degrees of symptoms.

### Target biology and disease→target evidence

**Curated assessment (STRONG):** Cystic fibrosis is an autosomal recessive multisystem disease caused by CFTR variants that impair chloride/bicarbonate transport; more than 2,000 CFTR variants are described, with F508del the most common. Open Targets CF-causing gene evidence is strong: CFTR association 0.92 with clinical 0.994, genetic_association 0.956, affected_pathway 0.929, animal_model 0.564. The specific p.Phe312del genotype-phenotype relationship is atypical: a 2022 JCI Insight study reports function inconsistent with phenotype (PMID 35315358), so CFTR disease causality is strong at the gene level but variant-level interpretation needs care.

**CFTR**
- MyGene: CF transmembrane conductance regulator; Entrez 1080; Ensembl ENSG00000001626; locus {"chr": "7", "end": 117715971, "ensemblgene": "ENSG00000001626", "start": 117287120, "strand": 1}; aliases ABC35, ABCC7, CF, CFTR/MRP, MRP7
- MyGene summary: This gene encodes a member of the ATP-binding cassette (ABC) transporter superfamily. The encoded protein functions as a chloride channel, making it unique among members of this protein family, and controls ion and water secretion and absorption in epithelial tissues. Channel activation is mediated by cycles of regulatory domain phosphorylation, ATP-binding by the nucleotide-binding domains, and ATP hydrolysis. Mutations in this gene cause cystic fibrosis, the most common lethal genetic disorder...
- UniProt: P13569 (CFTR_HUMAN), 1480 aa; function/topology: Epithelial ion channel that plays an important role in the regulation of epithelial ion and water transport and fluid homeostasis (PubMed:26823428). Mediates the transport of chloride ions across the cell membrane (PubMed:10792060, PubMed:11524016, PubMed:11707463, PubMed:12519745, PubMed:12529365, PubMed:12588899, PubMed:12727866, PubMed:15010471, PubMed:17036051, PubMed:1712898, PubMed:17182731, PubMed:19398555, PubMed:19621064, PubMed:22178883, PubMed:25330774, PubMed:26846474, PubMed:28087700, PubMed:8910473, PubMed:9804160). Possesses an intrinsic ATPase activity and utilizes ATP to gate its channel; the passive flow of anions through the channel is gated by cycles of ATP binding and hydrolysis by the ATP-binding domains (PubMed:11524016, PubMed:15284228, PubMed:26627831, PubMed:8910473). The ion channel is also permeable to HCO(3)(-); selectivity depends on the extracellular chlori...
- UniProt PDB cross-references: 1XMI, 1XMJ, 2BBO, 2BBS, 2BBT, 2LOB, 2PZE, 2PZF, 2PZG, 3GD7
- Open Targets: CFTR (CF transmembrane conductance regulator) — ENSG00000001626; genomic location {"chromosome": "7", "start": 117287120, "end": 117715971, "strand": "POSITIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=True; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **cystic fibrosis**: score **0.921**; datatype scores {"clinical": 0.994, "genetic_literature": 0.862, "affected_pathway": 0.929, "literature": 0.998, "genetic_association": 0.956, "animal_model": 0.564}.
- Top Open Targets associated diseases: cystic fibrosis (0.92); congenital bilateral aplasia of vas deferens from CFTR mutation (0.82); hereditary chronic pancreatitis (0.72); bronchiectasis with or without elevated sweat chloride 1 (0.70); congenital bilateral absence of vas deferens (0.60); bronchiectasis (0.58)

### Drug pharmacology and target→drug evidence

**Curated assessment (UNSUPPORTED):** Ivacaftor (VX-770) is a CFTR potentiator that increases open probability of phosphorylated CFTR at the cell membrane; PDB 6O2P is a CFTR-ivacaftor complex, and 7OTG/8EIQ illustrate potentiator/CFTR contexts. It is approved for CFTR gating mutations such as G551D and other responsive variants, not F508del monotherapy. For p.Phe312del, primary/heterologous functional data show negligible response to ivacaftor (PMID 35315358), so the target-drug link for this specific variant should be graded unsupported/refuted despite strong general CFTR pharmacology.

- **ChEMBL mechanism records:**
  - Cystic fibrosis transmembrane conductance regulator positive modulator — action **POSITIVE MODULATOR**; target **Cystic fibrosis transmembrane conductance regulator** (CHEMBL4051; Homo sapiens); phase 4
- **FDA label snapshot (Kalydeco):**
  - indications_and_usage: 1 INDICATIONS AND USAGE KALYDECO is indicated for the treatment of cystic fibrosis (CF) in patients aged 1 month and older who have at least one mutation in the CFTR gene that is responsive to ivacaftor potentiation based on clinical and/or in vitro assay data [see Clinical Pharmacology (12.1) and Clinical Studies (14) ] . If the patient's genotype is unknown, an FDA-cleared CF mutation test should be used to detect the presence of a CFTR mutation followed by verification with bi-directional sequencing when recommended by the mutation test instructions for use. KALYDECO is a cystic fibrosis tr...
  - mechanism_of_action: 12.1 Mechanism of Action Ivacaftor is a potentiator of the CFTR protein. The CFTR protein is a chloride channel present at the surface of epithelial cells in multiple organs. Ivacaftor facilitates increased chloride transport by potentiating the channel open probability (or gating) of CFTR protein located at the cell surface. The overall level of ivacaftor-mediated CFTR chloride transport is dependent on the amount of CFTR protein at the cell surface and how responsive a particular mutant CFTR protein is to ivacaftor potentiation. CFTR Chloride Transport Assay in Fischer Rat Thyroid (FRT) cell...
- **PDB full-text search hits for drug name:**
  - PDB 7OTG: Structure of ABCB1/P-glycoprotein in the presence of the CFTR potentiator ivacaftor; resolution [5.4]
  - PDB 6O2P: Complex of ivacaftor with cystic fibrosis transmembrane conductance regulator (CFTR); resolution [3.3]
  - PDB 8EIQ: The complex of phosphorylated human delta F508 cystic fibrosis transmembrane conductance regulator (CFTR) with Trikafta [elexacaftor (VX-445), tezacaf...; resolution [3.0]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Ivacaftor approved 2012 for cystic fibrosis patients with responsive CFTR mutations; p.Phe312del showed negligible response in functional study, so the variant-specific target-drug claim is not supported.
- **Trial counts (snapshot):** condition-matched=189; all-indication drug query=202; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT02875366 | PHASE4 | COMPLETED | 70 | Cystic Fibrosis; LUM/IVA; Placebo | Relative (Percent) Change From Baseline in Maximal Oxygen Consumption (VO2max) During Cardiopulmonary Exercise... |
| NCT05274269 | PHASE3 | COMPLETED | 307 | Cystic Fibrosis; ELX/TEZ/IVA; IVA | Absolute Change in Percent Predicted Forced Expiratory Volume in 1 Second (ppFEV1) |
| NCT00909532 | PHASE3 | COMPLETED | 167 | Cystic Fibrosis; Ivacaftor; Placebo | Absolute Mean Change From Baseline in Percent Predicted Forced Expiratory Volume in 1 Second (FEV1) Through We... |
| NCT05882357 | PHASE3 | COMPLETED | 67 | Cystic Fibrosis; ELX/TEZ/IVA; IVA | Part A: Observed Pre-dose Concentration (Ctrough) of ELX, TEZ, IVA, and Their Relevant Metabolites (M23-ELX, M... |

### Evidence-chain anchors for evaluation

- PMID 35315358: CFTR p.Phe312del shows function inconsistent with phenotype and negligible response to ivacaftor.
- Open Targets cystic fibrosis-CFTR: 0.921; clinical 0.994; genetic_association 0.956; affected_pathway 0.929.
- PDB 6O2P: ivacaftor-CFTR complex; ivacaftor approved 2012 for responsive CFTR mutations.
- Ivacaftor pivotal mechanism paper: G551D potentiator trial (PMID 22047557); CF review (PMID 27140670).

### Key references (background only; never cite as evidence)

- CFTR bearing variant p.Phe312del exhibits function inconsistent with phenotype and negligible response to ivacaftor. 2022. JCI insight. Raraigh KS, Paul KC, Goralski JL, Worthington EN, Faino AV, Sciortino S, Wang Y, Aksit MA, Ling H, Osorio DL, Onchiri FM.... PMID 35315358 DOI
- Cystic fibrosis. 2016. Lancet (London, England). Elborn JS.. PMID 27140670 DOI00576-6)
- A CFTR potentiator in patients with cystic fibrosis and the G551D mutation. 2011. The New England journal of medicine. Ramsey BW, Davies J, McElvaney NG, Tullis E, Bell SC, Dřevínek P, Griese M, McKone EF, Wainwright CE, Konstan MW, Moss R.... PMID 22047557 DOI
- Rescue of CF airway epithelial cell function in vitro by a CFTR potentiator, VX-770. 2009. Proceedings of the National Academy of Sciences of the Unite.... Van Goor F, Hadida S, Grootenhuis PD, Burton B, Cao D, Neuberger T, Turnbull A, Singh A, Joubran J, Hazlewood A, Zhou J,.... PMID 19846789 DOI
- Elexacaftor-Tezacaftor-Ivacaftor for Cystic Fibrosis with a Single Phe508del Allele. 2019. The New England journal of medicine. Middleton PG, Mall MA, Dřevínek P, Lands LC, McKone EF, Polineni D, Ramsey BW, Taylor-Cousar JL, Tullis E, Vermeulen F,.... PMID 31697873 DOI

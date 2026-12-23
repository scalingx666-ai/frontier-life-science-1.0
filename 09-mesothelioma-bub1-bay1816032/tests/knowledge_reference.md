# Task 09 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 09 — malignant pleural mesothelioma → BUB1 → BAY-1816032

**Category:** Preclinical genetic dependency (BUB1) with a tool kinase inhibitor (BAY-1816032) in malignant pleural mesothelioma
**Indication status:** BAY-1816032 not approved; no registered clinical trials; ChEMBL max phase not defined
**Disease→target grade:** MODERATE
**Target→drug grade:** MODERATE
**One-line assessment:** BUB1 kinase is a CRISPR-defined dependency in malignant pleural mesothelioma cell models; BAY-1816032 is a selective BUB1 inhibitor with xenograft synergy data, but both links are preclinical with no human genetic or clinical validation.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0005112** — malignant pleural mesothelioma; Wikipedia |
| Target(s) | **BUB1**; MyGene symbol BUB1, Entrez 699, Ensembl ENSG00000169679; UniProt O43683 (BUB1_HUMAN), 1085 aa; OT target ENSG00000169679; synonyms Mitotic checkpoint serine/threonine-protein kinase BUB1, hBUB1, BUB1 |
| Drug | ChEMBL CHEMBL5084426; type Unknown; PubChem CID 118958833; formula C27H24F2N6O4; MW 534.5; InChIKey QVOGVAVHOLLLAZ-UHFFFAOYSA-N |
| Selected PDB | 2LAH, 4A1G, 4QPM, 4R8Q, 5DMZ, 6F7B |

### Disease background

- **Open Targets description:** A malignant neoplasm that arises from mesothelial cells in the pleura and shows a diffuse growth pattern. It arises on the parietal and sometimes visceral pleura as multiple small nodules that later become confluent and invade the chest wall adipose tissue and muscle. Asbestos exposure is the main cause for the development of pleural malignant mesothelioma. It usually affects patients over sixty years of age. The latency period is long. Patients usually present with pleural effusion, dyspnea and chest wall pain. Additional signs and symptoms include chills, sweating, weight loss, and weakness. Morphologic variants include epithelioid, desmoplastic, sarcomatoid, and biphasic mesothelioma. The clinical course is usually aggressive.
- **Therapeutic areas:** respiratory or thoracic disease, cancer or benign tumor
- **Wikipedia summary (snapshot):** Mesothelioma is a type of cancer that develops from the thin layer of tissue that covers many of the internal organs. The area most commonly affected is the lining of the lungs and chest wall. Less commonly the lining of the abdomen and rarely the sac surrounding the heart, or the sac surrounding each testis may be affected. Signs and symptoms of mesothelioma may include shortness of breath due to fluid around the lung, a swollen abdomen, chest wall pain, cough, feeling tired, and weight loss. These symptoms typically come on slowly.

### Target biology and disease→target evidence

**Curated assessment (MODERATE):** A genome-wide CRISPR screen comparing three MPM cell lines with nonmalignant mesothelial cells identified BUB1, a mitotic checkpoint serine/threonine kinase, as a high-confidence dependency; genetic depletion or pharmacological BUB1 inhibition impaired MPM cell survival (PMID 40180891). MPM is driven by asbestos-associated alterations in BAP1, CDKN2A, NF2 and others; BUB1 is a chromosomal-instability vulnerability rather than a classic MPM driver. Open Targets MPM top targets are TYMS 0.58, DHFR 0.56, GART 0.56, BAP1 0.47, CDKN2A 0.47; disease-target evidence is moderate preclinical.

**BUB1**
- MyGene: BUB1 mitotic checkpoint serine/threonine kinase; Entrez 699; Ensembl ENSG00000169679; locus {"chr": "2", "end": 110678098, "ensemblgene": "ENSG00000169679", "start": 110635468, "strand": -1}; aliases BUB1A, BUB1L, MCPH30, hBUB1
- MyGene summary: This gene encodes a serine/threonine-protein kinase that play a central role in mitosis. The encoded protein functions in part by phosphorylating members of the mitotic checkpoint complex and activating the spindle checkpoint. This protein also plays a role in inhibiting the activation of the anaphase promoting complex/cyclosome. This protein may also function in the DNA damage response. Mutations in this gene have been associated with aneuploidy and several forms of cancer. Alternate splicing r...
- UniProt: O43683 (BUB1_HUMAN), 1085 aa; function/topology: Serine/threonine-protein kinase that performs 2 crucial functions during mitosis: it is essential for spindle-assembly checkpoint signaling and for correct chromosome alignment. Has a key role in the assembly of checkpoint proteins at the kinetochore, being required for the subsequent localization of CENPF, BUB1B, CENPE and MAD2L1. Required for the kinetochore localization of PLK1. Required for centromeric enrichment of AUKRB in prometaphase. Plays an important role in defining SGO1 localization and thereby affects sister chromatid cohesion. Promotes the centromeric localization of TOP2A (PubMed:35044816). Acts as a substrate for anaphase-promoting complex or cyclosome (APC/C) in complex with its activator CDH1 (APC/C-Cdh1). Necessary for ensuring proper chromosome segregation and binding to BUB3 is essential for this function. Can regulate chromosome segregation in a kinetochore-indepen...
- UniProt PDB cross-references: 2LAH, 4A1G, 4QPM, 4R8Q, 5DMZ, 6F7B, 7B1F, 7B1H, 7B1J, 9RJ2
- Open Targets: BUB1 (BUB1 mitotic checkpoint serine/threonine kinase) — ENSG00000169679; genomic location {"chromosome": "2", "start": 110635468, "end": 110678098, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=False; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=True; SM/Druggable Family=True
- Open Targets association with **malignant pleural mesothelioma**: not in the top 30 target-associated diseases for this target in the snapshot.
- Top Open Targets associated diseases: microcephaly 30, primary, autosomal recessive (0.62); neurodegenerative disease (0.55); colorectal cancer (0.45); mosaic variegated aneuploidy syndrome (0.37); colon carcinoma (0.33); lobular capilliary hemangioma (0.15)

### Drug pharmacology and target→drug evidence

**Curated assessment (MODERATE):** BAY-1816032 is the first reported potent, selective, orally bioavailable BUB1 kinase inhibitor; PDB 6F7B is the human BUB1 kinase domain in complex with BAY-1816032, and PMID 30429199 shows inhibition of BUB1 signaling, single-agent antiproliferative activity, and sensitization to taxanes, ATR and PARP inhibitors in vitro/in vivo. No clinical trials or pharmacokinetic/toxicity data in humans were found; target-drug evidence is moderate preclinical.

- **ChEMBL mechanism records:** no curated mechanism record retrieved in the snapshot (use FDA label, primary literature and structural data; see curated assessment).
- **FDA label snapshot:** no approved drug label retrieved (investigational/not FDA-approved for this indication, or no exact match).
- **PDB full-text search hits for drug name:**
  - PDB 6F7B: Crystal structure of the human Bub1 kinase domain in complex with BAY 1816032; resolution [2.0]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** BAY-1816032 not approved; no registered clinical trials; ChEMBL max phase not defined.
- **Trial counts (snapshot):** no ClinicalTrials.gov studies retrieved for the drug query.
- **Condition-matched query returned 0 studies:** query.intr=BAY-1816032, query.cond=mesothelioma

### Evidence-chain anchors for evaluation

- CRISPR screen identifies BUB1 dependency in MPM (PMID 40180891); no BUB1 human germline/somatic causal lesion.
- PDB 6F7B: human BUB1 kinase domain with BAY-1816032.
- BAY-1816032 preclinical sensitizes tumors to taxanes/ATR/PARP inhibitors (PMID 30429199); no registered trials.
- Open Targets MPM top targets TYMS 0.58, DHFR 0.56, GART 0.56, BAP1 0.47, CDKN2A 0.47; BUB1 not top.
- No ChEMBL mechanism/max-phase record for BAY-1816032; evidence is journal/preclinical only.

### Key references (background only; never cite as evidence)

- Genome-wide CRISPR screen identifies BUB1 kinase as a druggable vulnerability in malignant pleural mesothelioma. 2025. Cell death & disease. Cakiroglu E, Eris S, Oz O, Karakülah G, Senturk S.. PMID 40180891 DOI
- Inhibition of BUB1 Kinase by BAY 1816032 Sensitizes Tumor Cells toward Taxanes, ATR, and PARP Inhibitors <i>In Vitro</i> and <i>In Vivo</i>. 2019. Clinical cancer research : an official journal of the Americ.... Siemeister G, Mengel A, Fernández-Montalván AE, Bone W, Schröder J, Zitzmann-Kolbe S, Briem H, Prechtl S, Holton SJ, Mön.... PMID 30429199 DOI

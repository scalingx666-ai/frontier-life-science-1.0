# Task 19 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 19 — allergic rhinitis → HRH1 → chlorphenamine

**Category:** Approved first-generation H1 antihistamine (allergic rhinitis)
**Indication status:** Chlorphenamine (chlorpheniramine) approved 1950; OTC for hay fever/allergic rhinitis symptoms
**Disease→target grade:** STRONG
**Target→drug grade:** STRONG
**One-line assessment:** Histamine H1 receptor activation is a central driver of allergic rhinitis symptoms; chlorphenamine is a first-generation H1 antagonist/inverse agonist with established clinical efficacy, but sedation and anticholinergic effects reflect its lack of peripheral selectivity.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0011786** — allergic rhinitis; Wikipedia |
| Target(s) | **HRH1**; MyGene symbol HRH1, Entrez 3269, Ensembl ENSG00000196639; UniProt P35367 (HRH1_HUMAN), 487 aa; OT target ENSG00000196639; synonyms Histamine H1 receptor, H1-R, H1R |
| Drug | ChEMBL CHEMBL505; pref_name CHLORPHENIRAMINE; max phase 4.0; first approval 1950; type Small molecule; ATC R06AB54, R06AB04; DrugBank Chlorpheniramine; PubChem CID 2725; formula C16H19ClN2; MW 274.79; InChIKey SOYKEARSMXGVTM-UHFFFAOYSA-N; UNII 3U6IO1965U |
| Selected PDB | 3RZE, 7DFL, 8X5X, 8X5Y, 8X63, 8X64 |

### Disease background

- **Open Targets description:** Inflammation of the nasal mucous membranes caused by an IgE-mediated response to external allergens. The inflammation may also involve the mucous membranes of the sinuses, eyes, middle ear, and pharynx. Symptoms include sneezing, nasal congestion, rhinorrhea, and itching. It may lead to fatigue, drowsiness, and malaise thus causing impairment of the quality of life.
- **Therapeutic areas:** respiratory or thoracic disease, immune system disorder
- **Wikipedia summary (snapshot):** Allergic rhinitis, of which the seasonal type is called hay fever, is a type of inflammation in the nose that occurs when the immune system overreacts to allergens in the air. It is classified as a type I hypersensitivity reaction. Signs and symptoms include a runny or stuffy nose, sneezing, red, itchy, and watery eyes, and swelling around the eyes. The fluid from the nose is usually clear. Symptom onset is often within minutes following allergen exposure, and can affect sleep and the ability to work or study. Some people may develop symptoms only during specific times of the year, often as a result of pollen exposure. Many people with allergic rhinitis also have asthma, allergic conjunctivitis, or atopic dermatitis.

### Target biology and disease→target evidence

**Curated assessment (STRONG):** Histamine released from mast cells during IgE-mediated allergic reactions activates HRH1 on nasal sensory nerves, epithelium and vessels, causing sneezing, rhinorrhea, itching and congestion. Open Targets allergic rhinitis-HRH1 association is 0.616 with clinical 0.994; allergic rhinitis top targets are FLG 0.71, CHRM3 0.65, IL33 0.62, HRH1 0.62, TRPV1 0.61. Antihistamine efficacy across decades and HRH1 pharmacogenetics support a strong disease-target link.

**HRH1**
- MyGene: histamine receptor H1; Entrez 3269; Ensembl ENSG00000196639; locus {"chr": "3", "end": 11263731, "ensemblgene": "ENSG00000196639", "start": 11137093, "strand": 1}; aliases H1-R, H1R, HH1R, hisH1
- MyGene summary: Histamine is a ubiquitous messenger molecule released from mast cells, enterochromaffin-like cells, and neurons. Its various actions are mediated by histamine receptors H1, H2, H3 and H4. The protein encoded by this gene is an integral membrane protein and belongs to the G protein-coupled receptor superfamily. It mediates the contraction of smooth muscles, the increase in capillary permeability due to contraction of terminal venules, the release of catecholamine from adrenal medulla, and neurotr...
- UniProt: P35367 (HRH1_HUMAN), 487 aa; function/topology: G protein-coupled receptor for histamine, a biogenic amine that functions as an immune modulator and a neurotransmitter (PubMed:33828102, PubMed:8280179). Through the H1 receptor, histamine mediates the contraction of smooth muscles and increases capillary permeability due to contraction of terminal venules. Also mediates neurotransmission in the central nervous system and thereby regulates circadian rhythms, emotional and locomotor activities as well as cognitive functions (By similarity)
- UniProt PDB cross-references: 3RZE, 7DFL, 8X5X, 8X5Y, 8X63, 8X64, 8YN2, 9LRB, 9LRD
- Open Targets: HRH1 (histamine receptor H1) — ENSG00000196639; genomic location {"chromosome": "3", "start": 11137093, "end": 11263731, "strand": "POSITIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=True; SM/Druggable Family=True
- Open Targets association with **allergic rhinitis**: score **0.616**; datatype scores {"literature": 0.403, "clinical": 0.994}.
- Top Open Targets associated diseases: allergic rhinitis (0.62); seasonal allergic rhinitis (0.61); allergic disease (0.61); atopic conjunctivitis (0.61); Nasal congestion (0.61); urticaria (0.61)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Chlorphenamine is a first-generation H1-receptor antagonist/inverse agonist (DailyMed label: temporary relief of hay fever/allergic rhinitis symptoms). It penetrates the CNS, causing sedation and anticholinergic effects; it is also used with other drugs and has serotonin-toxicity/anticholinergic risk at high doses. ChEMBL returned no curated mechanism record in the snapshot, but the FDA label and pharmacological literature establish direct HRH1 blockade. Second-generation antihistamines (cetirizine, loratadine) provide peripheral selectivity with less sedation, a key comparative point.

- **ChEMBL mechanism records:** no curated mechanism record retrieved in the snapshot (use FDA label, primary literature and structural data; see curated assessment).
- **FDA label snapshot (SPRINSOL):**
  - indications_and_usage: Uses temporarily relieves these symptoms due to hay fever (allergic rhinitis) or other upper respiratory allergies: sneezing runny nose itching of the nose or throat itchy, watery eyes

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Chlorphenamine (chlorpheniramine) approved 1950; OTC for hay fever/allergic rhinitis symptoms.
- **Trial counts (snapshot):** condition-matched=6; all-indication drug query=59; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT03879772 | PHASE3 | COMPLETED | 679 | Rhinitis, Allergic, Seasonal; Mometasone furoate nasal spray; Beclomethasone dipropionate nasal spray | Change From Baseline in the Total Nasal Symptom Score (TNSS) at Day 8 as Assessed by Investigator |
| NCT02082054 | PHASE2 | UNKNOWN | 125 | Rhinitis, Seasonal, Allergic; PSE 120 mg, CM 8 mg, Atr 0.36 mg; PSE 120 mg, CM 8 mg, Atr 0.24 mg | Dose-ranging data for atropin |
| NCT02722083 | PHASE2 | TERMINATED | 1 | Rhinitis, Allergic; Chlorpheniramine maleate (BAY X002134); Placebo | The time to the meaningful relief, as defined by at least 15% of reduction from baseline in Total Symptom Scor... |
| NCT04790487 | PHASE2, PHASE3 | WITHDRAWN | 0 | Allergic Rhinitis, Nasal Congestion; CPM; Placebo | Daily Symptom Score (DSS) |

### Evidence-chain anchors for evaluation

- Approval 1950 (max phase 4); FDA OTC label indications: hay fever/allergic rhinitis symptoms.
- Open Targets allergic rhinitis-HRH1: 0.616; clinical 0.994; HRH1 is among top AR targets.
- ChEMBL CHEMBL505; mechanism record missing in snapshot; use DailyMed label + pharmacology as evidence.
- Clinical caveat: first-generation H1 antagonist crosses BBB, causes sedation and anticholinergic effects; avoid in older adults/glaucoma.
- HRH1 pharmacogenetics (PMID 30168182) is exploratory, not a validated prescribing biomarker.

### Key references (background only; never cite as evidence)

- Histamine H1 receptor gene polymorphism acts as a biological indicator of the prediction of therapeutic efficacy in patients with allergic rhinitis in the Chinese Han population. 2019. Journal of cellular biochemistry. Chu JT.. PMID 30168182 DOI
- Effect of Temperature and Humidity on the Allegro-inflammatory Factors and Allergic Rhinitis-related Behavior. 2022. Iranian journal of allergy, asthma, and immunology. Yonghua S, Mehrabi Nasab E, Liuo Y.. PMID 36640061 DOI

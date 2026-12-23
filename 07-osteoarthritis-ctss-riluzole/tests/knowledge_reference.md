# Task 07 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 07 — osteoarthritis → CTSS → riluzole

**Category:** Repurposing hypothesis (riluzole in osteoarthritis via CTSS/NOS1); not approved for OA
**Indication status:** Riluzole approved for ALS (1995); no condition-matched OA trials in snapshot
**Disease→target grade:** WEAK
**Target→drug grade:** WEAK
**One-line assessment:** Cathepsin S is elevated in OA synovium and is a plausible matrix-degrading protease, but human causal evidence is limited; riluzole is a sodium-channel/glutamate modulator approved for ALS with only docking/zebrafish repurposing data for CTSS in OA.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0005178** — osteoarthritis; Wikipedia |
| Target(s) | **CTSS**; MyGene symbol CTSS, Entrez 1520, Ensembl ENSG00000163131; UniProt P25774 (CATS_HUMAN), 331 aa; OT target ENSG00000163131; synonyms Cathepsin S, CTSS, cathepsin S |
| Drug | ChEMBL CHEMBL744; pref_name RILUZOLE; max phase 4.0; first approval 1995; type Small molecule; ATC N07XX02; DrugBank Riluzole; PubChem CID 5070; formula C8H5F3N2OS; MW 234.20; InChIKey FTALBRSUTCGOEG-UHFFFAOYSA-N; UNII 7LJ087RS6F |
| Selected PDB | 1GLO, 1MS6, 1NPZ, 1NQC, 2C0Y, 2F1G, 8S6J, 7WDB, 9F2H |

### Disease background

- **Open Targets description:** A noninflammatory degenerative joint disease occurring chiefly in older persons, characterized by degeneration of the articular cartilage, hypertrophy of bone at the margins and changes in the synovial membrane. It is accompanied by pain and stiffness, particularly after prolonged activity.
- **Therapeutic areas:** musculoskeletal or connective tissue disease, phenotype
- **Wikipedia summary (snapshot):** Osteoarthritis is a type of degenerative joint disease that results from breakdown of joint cartilage and underlying bone. A form of arthritis, it is believed to be the fourth leading cause of disability in the world, with an estimated 240 million people worldwide having activity-limiting osteoarthritis. The most common symptoms are joint pain and stiffness. Usually the symptoms progress slowly over years. Other symptoms may include joint swelling, decreased range of motion, and, when the back is affected, weakness or numbness of the arms and legs. The most commonly involved joints are the two near the ends of the fingers and the joint at the base of the thumbs, the knee and hip joints, and the joints of the neck and lower back. The symptoms can interfere with work and normal daily activities. Unlike some other types of arthritis, only the joints, not internal organs, are affected.

### Target biology and disease→target evidence

**Curated assessment (WEAK):** CTSS (cathepsin S) is a cysteine protease expressed in synovial macrophages/fibroblasts that degrades aggrecan/collagen and participates in antigen presentation; CTSS expression and activity are higher in OA synovium and synovial fluid (PMID 11920402, 24757147, 20180636). However, Open Targets shows no strong OA-CTSS association, OA top targets are GDF5 0.68, PTGS2 0.63, NGF 0.63, NR3C1 0.62, and human genetic causality for CTSS is not established. Disease-target evidence is moderate preclinical at best.

**CTSS**
- MyGene: cathepsin S; Entrez 1520; Ensembl ENSG00000163131; locus {"chr": "1", "end": 150765957, "ensemblgene": "ENSG00000163131", "start": 150730079, "strand": -1}; aliases n/a
- MyGene summary: The preproprotein encoded by this gene, a member of the peptidase C1 family, is a lysosomal cysteine proteinase that participates in the degradation of antigenic proteins to peptides for presentation on MHC class II molecules. The mature protein cleaves the invariant chain of MHC class II molecules in endolysosomal compartments and enables the formation of antigen-MHC class II complexes and the proper display of extracellular antigenic peptides by MHC-II. The mature protein also functions as an...
- UniProt: P25774 (CATS_HUMAN), 331 aa; function/topology: Thiol protease (PubMed:30612035). Key protease responsible for the removal of the invariant chain from MHC class II molecules and MHC class II antigen presentation (PubMed:30612035). The bond-specificity of this proteinase is in part similar to the specificities of cathepsin L (PubMed:30612035). Elicits itch by mediating cleavage and activation of MRGPRX1 (By similarity)
- UniProt PDB cross-references: 1GLO, 1MS6, 1NPZ, 1NQC, 2C0Y, 2F1G, 2FQ9, 2FRA, 2FRQ, 2FT2
- Open Targets: CTSS (cathepsin S) — ENSG00000163131; genomic location {"chromosome": "1", "start": 150730079, "end": 150765957, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=False; SM/Advanced Clinical=True; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=True; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **osteoarthritis**: not in the top 30 target-associated diseases for this target in the snapshot.
- Top Open Targets associated diseases: basal cell carcinoma (0.53); squamous cell carcinoma (0.46); skin cancer (0.43); skin neoplasm (0.41); cutaneous melanoma (0.33); atrial fibrillation (0.33)

### Drug pharmacology and target→drug evidence

**Curated assessment (WEAK):** Riluzole is approved for ALS; its ChEMBL mechanism is sodium-channel alpha-subunit blockade (CHEMBL2331043) with downstream glutamate modulation, not CTSS inhibition. A 2026 single-cell/network-pharmacology study proposed riluzole for OA based on zebrafish joint degeneration and molecular docking to CTSS/NOS1 (PMID 41993107); its MR analysis implicated SLC7A11 rather than CTSS itself. There is no biochemical CTSS inhibition constant, co-crystal structure, or human OA trial; target-drug evidence for CTSS is weak/docking-only.

- **ChEMBL mechanism records:**
  - Sodium channel alpha subunit blocker — action **BLOCKER**; target **Sodium channel alpha subunit** (CHEMBL2331043; Homo sapiens); phase 4
- **FDA label snapshot (Teglutik):**
- **PDB full-text search hits for drug name:**
  - PDB 8S6J: NavMs in complex with riluzole; resolution [2.15]
  - PDB 7WDB: Human TRPC5 channel in complex with riluzole; resolution [2.4]
  - PDB 9F2H: Crystal structure of SARS-CoV-2 N-protein C-terminal domain in complex with riluzole; resolution [1.3]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Riluzole approved for ALS (1995); no condition-matched OA trials in snapshot.
- **Trial counts (snapshot):** condition-matched=0; all-indication drug query=103; source=drug-only (all indications).

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT03127267 | PHASE3 | RECRUITING | 495 | Amyotrophic Lateral Sclerosis; Masitinib (6.0); Riluzole | ALSFRS-R |
| NCT07174492 | PHASE3 | NOT_YET_RECRUITING | 412 | Amyotrophic Lateral Sclerosis (ALS); Masitinib 4.5 mg/kg/day; Placebo | ALSFRS-R |
| NCT04745299 | PHASE3 | COMPLETED | 123 | Amyotrophic Lateral Sclerosis; Lenzumestrocel; Riluzole | Joint rank scores (CAFS, Combined Assessment of Functional and Survival) |
| NCT03039673 | PHASE2 | COMPLETED | 304 | Amyotrophic Lateral Sclerosis; Riluzole; IL-2 | Time to death from date of randomization to date of death |
- **Condition-matched query returned 0 studies:** query.intr=riluzole, query.cond=osteoarthritis
- **All-indication studies (not this indication):**
  - NCT03127267 — Efficacy and Safety of Masitinib Versus Placebo in the Treatment of ALS Patients (RECRUITING; PHASE3)
  - NCT07174492 — Efficacy and Safety of Masitinib in Combination With SoC Versus Placebo in the Treatment of ALS Patients (NOT_YET_RECRUITING; PHASE3)

### Evidence-chain anchors for evaluation

- ChEMBL CHEMBL744 max phase 4, first approval 1995; mechanism = sodium channel alpha subunit blocker, not CTSS.
- No OA condition-matched trials (0); 103 all-indication riluzole trials.
- CTSS is elevated in OA synovium/synovial fluid (PMID 11920402, 20180636, 24757147) but not a top OT OA target.
- 2026 repurposing paper (PMID 41993107): zebrafish OA model + docking to CTSS/NOS1; small sample, no human validation.
- The strongest weakness is absence of direct CTSS engagement and clinical OA evidence.

### Key references (background only; never cite as evidence)

- Single-Cell Transcriptomics Reveals Riluzole as an Osteoarthritis Candidate Drug via OB-NE Signaling Modulation and CTSS/NOS1 Inhibition. 2026. Drug design, development and therapy. Liu K, Li JL, Chen Y, Li YX, Deng JD, Gong Y, Cao C, Zeng Q, Xiao ZW, Wen KZ, Qu XC, Chen XD, Deng Y, Deng HW, Tan LJ.. PMID 41993107 DOI
- Comparison of cathepsins K and S expression within the rheumatoid and osteoarthritic synovium. 2002. Arthritis and rheumatism. Hou WS, Li W, Keyszer G, Weber E, Levy R, Klein MJ, Gravallese EM, Goldring SR, Brömme D.. PMID 11920402 DOI
- Gene expression pattern of cells from inflamed and normal areas of osteoarthritis synovial membrane. 2014. Arthritis & rheumatology (Hoboken, N.J.). Lambert C, Dubuc JE, Montell E, Vergés J, Munaut C, Noël A, Henrotin Y.. PMID 24757147 DOI
- Expression and activity profiling of selected cysteine cathepsins and matrix metalloproteinases in synovial fluids from patients with rheumatoid arthritis and osteoarthritis. 2010. Biological chemistry. Pozgan U, Caglic D, Rozman B, Nagase H, Turk V, Turk B.. PMID 20180636 DOI

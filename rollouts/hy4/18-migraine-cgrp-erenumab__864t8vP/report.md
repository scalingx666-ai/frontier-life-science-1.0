# Rebuilding the evidence chain: CGRP receptor (CALCRL/RAMP1) in episodic migraine, and erenumab engagement

## Verdict at a glance

| Link | What the public data actually support | Strength |
|---|---|---|
| Migraine → CGRP pathway, `CALCA`/`CALCB` locus | Genome-wide significant association, replicated in several cohorts with concordant allele direction and LD between lead SNPs | **Association + independent convergence** (not causal) |
| Migraine → CGRP pathway, `CALCRL`/`RAMP1` loci | No genome-wide significant common-variant signal in 7 sumstats + 123-locus table; no gene-level rare-coding-variant burden. Best regional p ≈ 1.4e-4 | **Weak / essentially null association**; the missing observation is named below |
| Erenumab → CGRP receptor binding | A 2.7 Å X-ray co-crystal of the Fab with the **isolated extracellular domain** of CALCRL/RAMP1 exists (`6UMG`), two independent copies in the asymmetric unit; measured interface, plus competition/epitope-mapping convergence | **Direct measurement + independent convergence** |
| Erenumab → blockade of CGRP signalling | Nanomolar cAMP inhibition with four related-receptor controls, sub-nanomolar competition-binding Ki, negative-control antibodies; steric occlusion of the CGRP peptide by the bound Fab from superposition of two experimental structures | **Perturbation with controls** for signalling; **structural prediction** (steric competition) for exact mechanism |
| Erenumab → episodic migraine | Placebo-controlled, randomized phase 2 trial with dose-response; target attribution is by convergence, not by a patient-side occupancy measurement | **Causal perturbation with controls** (clinical), target attribution indirect |

Premise correction: the brief says "no public antibody–receptor co-crystal exists". That is true only for the **full-length, 7-transmembrane receptor**. An X-ray co-crystal of the erenumab Fab with the *extracellular domain* (ECD) heterodimer of CALCRL + RAMP1 is public (`6UMG`). I used it as a direct measurement rather than substituting any docking calculation; no docking or ML structure prediction was used anywhere in this reconstruction.

## 0. Data used, processing, and rules observed

Conclusions below come only from my own computations on primary/near-primary files. Curated association, target, mechanism or activity resources were not used to establish any conclusion. The GWAS Catalog REST API was used **only to locate summary-statistics files and their metadata** (assembly, sample size, column format); all association numbers were recomputed from the files. Patent documents are used only as containers of numeric assay tables, antibody/clone name mappings and assay descriptions (not their narrative conclusions). PDB/mmCIF, UniProt, Ensembl/1000 Genomes LD, IMGT/mAb-DB, SAbDab2, GENCODE, FinnGen tabix, GitHub-hosted supplementary table, and ClinicalTrials.gov results are raw-data resources explicitly allowed by the brief.

| Data | Accession / path | Processing |
|---|---|---|
| Migraine GWAS, 513,266 multi-ethnic individuals | GWAS Catalog `GCST90000016.h.tsv.gz` (harmonised, GRCh38) | streamed 9,239,836 variants; regional extraction, 100-kb bins, clumping, empirical calibration |
| Migraine GWAS, UKB 394,626 | `GCST90468142.tsv.gz` (GWAS-SSF v1.0, GRCh37) | streamed 13,308,322 variants; same pipeline after GRCh38→GRCh37 lift of gene coordinates |
| Five further migraine sumstats | `GCST90671940`, `GCST90271641`, `GCST90129450`, `GCST90727115`, `GCST90000016` harmonised; `GCST90038646` had no tabix index | remote tabix region fetches (`pysam`) at candidate loci |
| FinnGen R11 migraine | `finngen_R11_G6_MIGRAINE.gz` | remote tabix region fetches only |
| 102,084-case migraine meta-analysis raw lead-locus table | `MIG_MA_MO_123loci.txt` (123 lead SNPs with beta, SE, P for migraine / with aura / without aura) | position and gene-window scans, subtype betas |
| UKB exome-wide migraine | `GCST90077745_buildGRCh38.tsv.gz` | 458,873 rare coding variants aggregated to 18,566 GENCODE protein-coding genes |
| 1000 Genomes LD | Ensembl REST `ld/human/pairwise` CEU and GBR | pairwise r²/D′ between cohort lead SNPs |
| Structures | `6UMG.cif` (X-ray 2.7 Å), `6UMH/I/J` (Fab-only), `6E3Y.cif` (cryo-EM 3.3 Å), UniProt `Q16602`, `O60894`, `P06881`, `O60895`, `O60896` | Biopython contact/SASA/superposition analysis, sequence identity/conservation |
| Antibody identity | IMGT/mAb-DB erenumab card; SAbDab2 `/sequence-similarity-search`; Google Patents `EP3653225B1`, `WO2010075238A1` | alias/clone mapping, sequence-similarity scoring, OCR of numeric table images |
| Functional assays | `WO2010075238A1` Table 11 (two PNG images), Table 15 (two PNG images), Examples 4–11 assay descriptions | RapidOCR + y/x clustering into CSV, own statistics |
| Human trial | ClinicalTrials.gov `NCT02630459` JSON results | own re-analysis of LS means, CIs, dose trend |

Code and outputs: `/app/analysis/code/` (`gwas_scan.py`, `gwas_scan2.py`, `multi_region.py`, `finngen_regions.py`, `gene_based.py`, `pathway_set.py`, `concordance.py`, `lift.py`, `interface.py`, `ramp_conservation.py`, `ocr_tables.py`, `table11.py`, `trial_analysis.py`, `patent_text.py`, `pdf_extract.py`); `/app/analysis/results/` (JSON/TSV/CSV/txt summaries and regional extractions); `/app/analysis/data/` (downloaded raw files). Each number below is in a command output in the trajectory and in those files.

## 1. Link 1: does the CGRP pathway carry genetic signal in migraine?

### 1.1 Methods and controls

Gene coordinates came from Ensembl REST (GRCh38: `CALCA` chr11:14,966,622–14,972,357; `CALCB` chr11:14,904,997–15,083,701; `CALCRL` chr2:187,341,946–187,448,506; `RAMP1` chr2:237,858,893–237,923,438) and were lifted to GRCh37 with Ensembl `map` for the UKB scan. Regions were gene ±250 kb (full sumstats) or ±~450 kb (remote tabix). I computed: number of variants, minimum p, number of p<5e-8 variants, 500-kb clumps of genome-wide significant (GWS) SNPs, genomic inflation λ_GC, and an **empirical locus calibration**: every 100-kb genomic bin's minimum p was ranked against bins in the same SNP-count decile (so LD and local variant density are accounted for empirically rather than by an unverified parametric model). Positive control `LRP1` (a strong migraine locus in these files) verifies the pipeline can find real loci; `RAMP2`, `RAMP3`, `CALCR`, `TRPA1`, `KCNK5` are negative-control genes. I additionally (i) aggregated rare coding variants to genes (Stouffer, MAF-weighted Stouffer, Fisher) with an empirical rank against all 18,566 genes with data, (ii) tested a `CALCA`+`CALCRL`+`RAMP1` set against 50,000 random three-bin sets, (iii) checked 1000 Genomes LD and allele direction across cohorts.

### 1.2 `CALCA`/`CALCB`: a replicated genome-wide association

| Cohort (data file) | Regional min p | GWS SNPs in region | Other evidence |
|---|---|---|---|
| `GCST90000016` (9,239,836 variants; λ_GC 1.235; 969 GWS SNPs, 21 independent 500-kb loci) | 7.683e-10 (`rs1496162`, G/A, OR 1.0582) | 20 | 100-kb bin chr11:14.9 Mb: 283 SNPs, **rank 5/2,796** SNP-density-matched bins, empirical p 0.00179 |
| `GCST90671940` (harmonised tabix) | 3.977e-9 | 19 | same locus, independent sumstats file |
| 102,084-case meta-analysis (123-locus table) | 2.43e-10 (`rs1003194`, chr11:15,126,085 GRCh37, beta 0.034, EA=A; P_MA 0.000793, P_MO 0.015435) | locus #75 `near_INSC`; 20,838 bp from `CALCB`, 132,182 bp from `CALCA` (GRCh37) | all 123 lead SNPs in the table have P_mig<5e-8 |
| `GCST90468142` UKB (13,308,322 variants; λ_GC 1.047; 808 GWS SNPs, 13 loci) | 6.57e-5 (`rs7121833`) | 0 | bin empirical p 0.0275; nominal, not GWS |
| FinnGen R11 (`G6_MIGRAINE`, remote tabix) | 1.132e-4 | 0 | nominal |
| `GCST90129450`, `GCST90271641`, `GCST90727115` | 8.47e-5, 0.008927, 0.004034 | 0 | nominal only |

The three lead SNPs are in LD in 1000 Genomes CEU/GBR: `rs1496162`–`rs1003194` r²=0.656/0.534 (D′=0.848/0.748); `rs1496162`–`rs7121833` r²=0.724/0.630 (D′≈1.000); `rs1003194`–`rs7121833` r²=0.575/0.448 (D′=0.933/0.824). Thus these are not three unrelated signals but one `CALCA`/`CALCB` region. Aligned to the G allele of `rs1003194`, the log-odds effects are −0.0481 (p=1.348e-7), −0.0489 (p=9.88e-5), −0.0188 (p=0.0645), −0.034 (p=2.43e-10) in the four cohorts: **4/4 concordant direction** (one-sided sign test p=0.0625, weak on its own); for `rs1496162` G the effects are +0.0566, +0.0475, +0.0183 (3/3 concordant). Cohort overlap (UKB/FinnGen-type samples feed large meta-analyses) means this is convergence with LD/direction checks, not a strict meta-analytic replication with independent samples.

**Strength: association (genome-wide significant) plus independent convergence across cohorts/assemblies/analysis pipelines. Not causal.** The variants are non-coding and near both `CALCA` and `CALCB`, so the gene assignment itself is an inference from position; no allelic series, expression QTL colocalization, or Mendelian-randomization instrument was established here (the Choquet harmonised file has no SE/EAF columns and the 102,084-case meta-analysis full sumstats are not public in the sources I could access, only its 123-locus lead table).

### 1.3 `CALCRL` and `RAMP1`: the genetic link is weak/absent

| Cohort | `CALCRL` min p | `RAMP1` min p |
|---|---|---|
| `GCST90000016` (±250 kb; 1,722 / 2,264 SNPs) | 0.006383 (`rs11893893`); 0 GWS; bin emp. p 0.571 (rank 1,573/2,757) | 0.001788; bin emp. p 0.767 |
| `GCST90468142` (±250 kb; 2,659 / 2,774 SNPs) | 0.000851; 0 GWS; bin emp. p 0.362 | 0.00163; bin emp. p 0.850 |
| `GCST90468142` harmonised tabix (±~450 kb) | **0.000137** (best across all files) | 0.000194 |
| `GCST90671940` | 0.001018 | 0.000202 |
| `GCST90129450` | 0.001864 | 0.001290 |
| `GCST90271641` | 0.002005 | 0.000697 |
| `GCST90727115` | 0.009955 | 0.001598 |
| FinnGen R11 (±250 kb) | 0.000206 | 0.000488 |
| 102,084-case meta 123-locus table | **no lead SNP on chr2:186–190 Mb GRCh37** (covers `CALCRL` in both builds: GRCh37 188.21–188.31 Mb; GRCh38 187.34–187.45 Mb); no locus ID containing CALC/RAMP | no locus |

Rare-coding-variant gene aggregation (458,873 variants, median EAF 1.66e-5; 20,065 protein-coding genes, 18,566 with data): `CALCRL` has 10 variants, min p 0.00436, Stouffer Z=−0.01 (p_Z=0.989, rank 18,352/18,566), Fisher p=0.328; its empirical min-p p against 1,892 SNP-count-matched genes is 0.045, i.e. not even nominally significant after accounting for the 10 variants and ~19,000 genes. `CALCA` p_Z=0.155, `RAMP1` p_Z=0.0732 (11 variants, min p 0.0289) — no gene-level signal. Positive control `LRP1` is unambiguous (p=1.123e-28, bin rank 1/2,780 emp. p 3.60e-4 in `GCST90000016`; p=6.37e-27 with 63 GWS SNPs in UKB; p=1.489e-10 in FinnGen), while `RAMP2` (0.0835), `RAMP3` (0.573), `CALCR` (0.387), `TRPA1` (0.178), `KCNK5` (0.0558) show the calibration behaves as expected for ordinary loci.

Pathway-set test on the empirical per-locus p-values (`CALCA` 0.00179, `CALCRL` 0.57055, `RAMP1` 0.76701): Fisher χ²=14.31, permutation p=0.0269 over 50,000 random matched triples. But `CALCA` alone gives empirical p=0.0017; the `CALCRL`+`RAMP1` pair gives p=0.797, and the control set `RAMP2`+`RAMP3`+`CALCR` gives 0.237. **The apparent "CGRP pathway" genetic signal is entirely the `CALCA`/`CALCB` locus**; `CALCRL`/`RAMP1` contribute no detectable common- or rare-variant association in these data.

**Strength: weak/null association.** Exactly what is missing: (a) a genome-wide significant common-variant signal at `CALCRL`, or a well-powered gene-based/rare-variant burden computed from individual-level genotypes rather than published per-variant summaries; (b) a *cis*-eQTL/pQTL colocalization or Mendelian-randomization instrument for `CALCRL`/`RAMP1` with an LD reference and fine-mapping, which would at best give a **causal prediction**; (c) human loss-of-function carriers or a controlled perturbation of `CALCRL` in a disease-relevant system, which would be needed for causal genetics. Note that the largest migraine GWAS's full summary statistics are not public in the sources I could access (only its 123 lead-locus table), so a gene-based test on that exact meta-analysis could not be run. Also, all GWAS here are for "migraine" (some with aura/without-aura sub-analyses), not specifically episodic migraine; the episodic phenotype is established from the trial (§2.7), not the genetic data.

## 2. Link 2: does erenumab bind the CGRP receptor and block CGRP signalling?

### 2.1 Identity chain (what "erenumab" refers to in each file)

- RCSB full-text "erenumab" returns 10 polymer entities in 4 X-ray entries: `6UMG` (2.7 Å; Fab heavy/light + CALCRL ECD + RAMP1 ECD), `6UMH` (2.15 Å), `6UMI` (2.4 Å), `6UMJ` (2.7 Å) (three Fab-only crystal forms). No structure contains the 7TM receptor together with the Fab.
- Deposited `6UMG` sequences are named "erenumab Fab heavy chain, IgG1" / "erenumab Fab light chain, IgG1"; heavy V region begins `QVQLVESGGGVVQPGRSLRLSCAASGFTFSSFGMH...`, light `QSVLTQPPSVSAAPGQKVTISCSGSSSNIGNNYVS...`. SAbDab2 sequence-similarity search with these sequences returns the same canonical antibody `sabdab2_H0204L01M1` at 100% identity for the 6 instances in `6UMG`, `6UMH`, `6UMI`, `6UMJ`; the next non-identical antibody is 85.39% identical.
- IMGT/mAb-DB erenumab entry lists aliases `AMG 334`, `AMG-334`, `erenumab-aooe`, isotype IgG2-lambda. `EP3653225B1` states "AMG 334 (also referred to herein as antibody 4E4)" and "AMG 334 (i.e., 4E4 antibody)"; `WO2010075238A1` numbers its blocking clones as `04E4.2`, etc. This alias/clone chain is how the functional data of §2.4 are attached to the crystallographic antibody. **Caveat:** the patent's separate sequence-listing text file was not retrievable from the public sources I used, so the `4E4` → `04E4.2` link is name-based, not sequence-verified. That is the weakest joint in the identity chain, and it affects attribution of the numeric assays, not the crystallographic binding evidence.

### 2.2 Direct measurement of binding: the `6UMG` co-crystal

I parsed the mmCIF and computed heavy-atom contacts ≤4.0 Å, N/O contacts ≤3.5 Å, and buried surface area (Shrake–Rupley, 960 points, computed on whole assemblies) for both crystallographic copies, using UniProt auth numbering (verified: 109/111 `CALCRL` ECD residues and 81/81 `RAMP1` residues match `Q16602`/`O60894` at their auth positions; the two exceptions are expression-tag residues numbered 21/22).

| Quantity | copy 1 (H,L vs C,R) | copy 2 (h,l vs c,r) |
|---|---|---|
| Fab–receptor residue contact pairs / atom pairs ≤4 Å | 52 / 244 | 51 / 224 |
| Contacts to CALCRL : RAMP1 chains | 40 : 12 | 39 : 12 |
| Epitope residues (CALCRL + RAMP1) | 30 (24 + 6) | 29 (23 + 6) |
| Paratope residues (heavy + light CDR regions) | 24 | 23 |
| Buried surface area | 1,459 Å² | 1,223 Å² |
| N/O contacts ≤3.5 Å (H-bond range) | 23 | 21 |
| Minimum Fab–receptor distance | 2.41 Å (CALCRL), 2.78 Å (RAMP1) | 2.55 Å, 2.67 Å |

The epitope is **discontinuous and bipartite**: CALCRL 23–26, 38, 41, 70–72, 92, 94, 95, 114, 116, 117, 119–122, 124, 128, 131–133 and RAMP1 70, 71, 74, 78, 83, 84; paratope contacts are confined to the variable-domain loop positions H28/31/53–56/102–115 and L31–33/52/67/94–95. A continuous, two-subunit, ~1.3–1.5k Å² interface seen twice in the same crystal is a **direct measurement of binding to the CALCRL/RAMP1 ECD heterodimer** — the receptor that erenumab is claimed to engage — not a docking prediction or a correlation.

### 2.3 Mechanism of blockade: prediction from superposition of two experimental structures

From `6E3Y` (3.3 Å cryo-EM of CGRP + full CALCRL/RAMP1 receptor + Gs), I found 74 residue-contact pairs / 204 atom pairs ≤4 Å between the CGRP peptide (chain P, residues 1–37) and the receptor: 42 CALCRL positions (20 in the ECD, 22 in extracellular loops/7TM) and RAMP1 84, 85. Against the 190 modeled ECD residues as background, the erenumab epitope (30 UniProt positions) overlaps the CGRP footprint (22 ECD positions) at **15 residues** — CALCRL 70, 71, 72, 92, 94, 95, 114, 116, 117, 119, 121, 122, 124, 128 and RAMP1 84 — hypergeometric p=6.52e-11, Jaccard 0.405.

I then superimposed the `6UMG` ECD onto the `6E3Y` ECD using 89 common CALCRL Cα atoms (RMSD 2.03 Å) and applied that rigid transform to the Fab: **130 Fab–CGRP heavy-atom pairs ≤2 Å**, 443 ≤3 Å, minimum distance 0.14 Å, clashing with CGRP residues 21–23 and 27–37 (the C-terminal half of the peptide). As an alignment control, using 78 common RAMP1 Cα atoms instead (RMSD 0.79 Å) gives 175 pairs ≤2 Å and min distance 0.52 Å. Eleven of 43 CGRP-contact receptor residues are within 4 Å of the Fab, 20 within 8 Å; the Fab is ≥8.14 Å from the CALCRL 7TM bundle, i.e. it sits over the ECD peptide-binding groove, not over the membrane domain.

**Strength: structural prediction of competitive/steric antagonism, supported by two direct structures, two independent alignments, and a statistically extreme epitope/footprint overlap.** It is still a prediction about the mechanism: superposition of a truncated, His-tagged ECD crystal and a 3.3 Å cryo-EM receptor at 2 Å RMSD cannot prove that the antibody is a neutral antagonist rather than also an inverse agonist, nor provide binding kinetics on the intact receptor. No full-length receptor–Fab structure and no raw SPR/BLI sensorgrams were available.

### 2.4 Functional blockade: perturbation with controls

`WO2010075238A1` Example 4 describes the cAMP assay (HTB-10 / SK-N-MC cells endogenously expressing CRLR+RAMP1, 10,000 cells/well, LANCE cAMP kit, 30 min antibody pre-incubation, 1 nM human α-CGRP, 15 min stimulation, POC curve fits); Example 5 describes 125I-hαCGRP competition binding to 10 μg/well HTB-10 membranes. Table 11 is a numeric image; I OCR'd it (RapidOCR; ~1.0 confidence, visually verified for image 1), clustered OCR boxes by y/x into rows, and obtained 26 complete clone rows (one partial row was dropped).

- hCGRP-receptor cAMP IC50 across 26 clones: median 4.86 nM, range 1.4–18.3 nM; Ki: median 0.086 nM, range 0.015–0.291 nM.
- **All four control receptor columns** (rat CGRP receptor, human amylin, human AM1 = CRLR+RAMP2, human AM2 = CRLR+RAMP3) are `>1000 nM` for all 26 clones; even the weakest clone is ≥54.6-fold selective.
- Clone `04E4.2` (name-chain to erenumab): IC50 2.38 nM (human CGRP receptor), 3.52 nM (cynomolgus), all four controls >1000 nM → **>420-fold selectivity**; Ki 0.015 nM (Ki/IC50 = 0.0063).
- Across clones, IC50 and Ki co-vary: Spearman ρ=0.815 (p=3.91e-7), Pearson on logs r=0.778 (p=2.86e-6); human vs cynomolgus log IC50 r=0.872 (p=6.56e-9).
- Example 11 / Table 15 negative controls: 10 commercially available antibodies against CRLR or RAMP1 individually gave HTB-10 activity **ND (no detectable) 6, VW (very weak) 2, W (weak) 2**, in the concentration range where the blocking antibodies were potent. So binding one receptor subunit is not sufficient; the bipartite conformational epitope matters.

**Strength: perturbation with controls (in vitro)** for "this antibody family, including the 4E4/AMG 334 clone, blocks CGRP-induced cAMP signalling"; plus **direct competition-binding measurement** (Ki from 125I-CGRP displacement, a fitted number rather than raw counts). The receptor-selectivity panel, species panel, and negative-control antibodies rule out generic cytotoxicity or Fc effects as explanations. Caveats: IC50/Ki are reported curve fits, not raw dose-response points; the clone identity is name-based (§2.1).

### 2.5 Independent convergence on the same epitope

All of the following are raw-method observations in `WO2010075238A1`, compared here against my own `6UMG` interface:

- Example 7 (Biacore epitope binning): injected `4E4` (with 1E11, 2E7, 12G8) produces no second binding event over receptor captured on immobilized 3B6 → all blocking antibodies share one strongly overlapping epitope; a blank mock-coupled reference surface was used.
- Example 9 (human/rat chimeric receptors + FACS): RAMP1 regions Q28–A34, Q43–E53, **R67–E78** affect binding, with R67–E78 most important for blocking antibodies; four of my measured RAMP1 epitope residues (70, 71, 74, 78) lie in R67–E78. CALCRL L24–Q33 was dispensable, consistent with the structure where CALCRL contacts are spread across 23–133.
- Example 10 (AspN protease protection + LC-MS): neutralizing antibodies protect a RAMP1 peptide spanning Cys1–Arg86 (mature numbering), consistent with my RAMP1 70–84 contacts.
- Example 8 (reduced/non-reduced Western blot): `4E4`, 9F5, 3B6 detect the soluble CGRP R-muFc only non-reduced, while an anti-RAMP1 N-20 antibody detects both → conformational, disulfide-dependent epitope, exactly what the discontinuous structural epitope predicts.
- Sequence control: the six RAMP1 epitope residues (A70, D71, W74, E78, F83, W84) are only 2/6 identical in RAMP2 and 1/6 in RAMP3 (overall ECD 26–106 identity 24/81 and 26/81). This explains, structurally, why the AM1/AM2 controls in Table 11 show >1000 nM.

**Strength: independent convergence** from orthogonal biophysical, mutational, and biochemical methods on the crystallographic epitope. Each method alone is weaker than the co-crystal; together they make mis-identification of the binding site very unlikely.

### 2.6 In vivo pharmacodynamic engagement

`EP3653225B1` Example 1 reports a PK/PD analysis of capsaicin-induced dermal blood flow (a CGRP-dependent peripheral readout) in 52 single-dose subjects (40 healthy, 12 migraine patients) and 40 multiple-dose subjects (24 healthy, 16 migraine patients), with placebo and repeated capsaicin challenges: model-estimated baseline DBF increase 390 AU, maximum inhibition 90%, EC50 218 ng/mL, EC99 1140 ng/mL, significant inhibition vs placebo at day 8 with no significant effect on **pre**-capsaicin DBF, and loss of inhibition at late time points (≥113 days) as drug washed out. These are model estimates printed in the patent (not re-fit by me), so I treat them as supportive context rather than as primary evidence: they are consistent with reversible peripheral CGRP-receptor blockade in humans but do not by themselves prove the molecular target.

### 2.7 Clinical causal perturbation in episodic migraine

ClinicalTrials.gov `NCT02630459` is a randomized, double-blind, placebo-controlled phase 2 study of AMG 334 in **episodic migraine** (inclusion: ≥4 and <15 migraine days/month, <15 headache days/month), n=475. Primary endpoint (change from baseline in mean monthly migraine days at months 4–6), LS means with 95% CI:

| Group | LS mean (95% CI) | Reported difference vs placebo | p |
|---|---|---|---|
| Placebo | +0.06 (−0.46, 0.58) | — | — |
| 28 mg QM | −1.19 (−1.91, −0.47) | −1.25 | 0.004 |
| 70 mg QM | −2.25 (−2.78, −1.73) | −2.31 | <0.001 |
| 140 mg QM | −1.83 (−2.35, −1.31) | −1.89 | <0.001 |

I derived SEs from CI widths and verified the three reported LS differences (−1.89, −2.31, −1.25) reproduce exactly from the group LS means; a weighted log-dose trend test gives slope −1.005 (SE 0.161), z=−6.22, p=4.85e-10. The 50%-responder rates are 7.4% (placebo), 19.7%, 28.9%, 27.2% with common odds ratios 4.73/5.60/3.21 and p<0.001/<0.001/0.009. Acute migraine-medication days likewise decrease (−2.07 days for 70 mg, p<0.001). Randomization, blinding, placebo, multiple doses, and a pre-specified sequential testing procedure are the controls.

**Strength: causal perturbation with controls** that blocking something engaged by erenumab reduces episodic migraine frequency. It is not target-specific on its own (an off-target effect cannot be excluded by an RCT), which is why the structural and cellular evidence (§§2.2–2.5) is needed to attribute the effect to CALCRL/RAMP1 blockade. Together with the human PD data (§2.6) this also provides the strongest *functional* evidence for the disease→target link: it is causal for receptor blockade modifying migraine, but it does **not** rescue the missing genetic association at `CALCRL`.

## 3. Conclusions and remaining uncertainty

1. **Disease–target:** the CGRP pathway has one clear, replicated, genome-wide significant common-variant association at the ligand locus `CALCA`/`CALCB` (min p down to 2.43e-10 in the 102,084-case meta-analysis table; 7.683e-10 in the 513K sumstats; 20 and 19 GWS SNPs; empirical bin p 0.00179; LD r² 0.45–0.72 between cohort leads; 4/4 allele-direction concordance). This is **association + independent convergence**, not causality. Pathway-set enrichment (permutation p=0.0269) is entirely driven by `CALCA`. The claim that the pathway also carries genetic signal **at `CALCRL`/`RAMP1` is not supported** by the public data I could analyse: no GWS common variant in seven sumstats plus FinnGen R11 plus the 123-locus table (best min p 1.37e-4), no rare coding-variant gene burden (p_Z=0.989), no signal in the `CALCRL`+`RAMP1` subset (empirical p=0.797). That link stays weak, and I have not promoted correlation to cause.
2. **Target–drug:** erenumab binding is **directly measured** (2.7 Å co-crystal with the CALCRL/RAMP1 ECD, two NCS copies: 52/51 contact residue pairs, 1,459/1,223 Å² buried surface, contacts to both subunits), with **independent convergence** from competition binning, chimeric receptors, protease protection, redox-sensitive Western blots, SAbDab sequence identity, and RAMP1/2/3 sequence divergence. Blockade of CGRP signalling is **perturbation with controls** (2.38 nM cAMP IC50 for the `04E4.2`/4E4/AMG 334 clone, >420-fold selectivity over four related receptors, 0.015 nM competition-binding Ki, 10 negative-control subunit antibodies with no/weak activity), and the steric-competition mechanism is a **prediction** from superposition of two experimental structures (15/30 epitope residues in the CGRP footprint, hypergeometric p=6.52e-11; 130–175 steric clashes with CGRP residues 21–37). The human RCT is a **causal perturbation with controls** in episodic migraine, with target attribution by convergence.

Missing observations, and what would be needed:

- **Genetics at `CALCRL`:** a publicly accessible full-summary-statistics file for the largest migraine meta-analysis (or a larger multi-ancestry GWAS), individual-level rare-variant genotypes for a properly LD-aware SKAT/burden test, or a *cis*-eQTL/pQTL instrument with fine-mapping and colocalization plus LD reference for MR (that would be a causal *prediction*, not proof). Human `CALCRL` loss-of-function carrier phenotyping or CRISPR perturbation in trigeminal/vascular cells with appropriate controls would be needed for causal genetics.
- **Episodic-subtype genetics:** GWAS restricted to episodic migraine (rather than "migraine" or aura subgroups) to test whether the `CALCA` signal is episodic-specific. Available subtype numbers (`P_MA` 0.000793, `P_MO` 0.015435 at `rs1003194`) suggest aura enrichment but do not resolve episodic vs chronic.
- **Binding/mechanism completeness:** a structure or cryo-EM map of the Fab bound to the *intact* 7TM receptor; raw SPR/BLI sensorgrams for affinity/kinetics on intact receptor; raw cAMP dose-response points rather than fitted IC50; direct competition assays showing Schild-type surmountability vs non-surmountable antagonism; and a sequence listing for clone `4E4` to sequence-verify the functional-data attribution.
- **Clinical target attribution:** a measured receptor-occupancy / target-engagement biomarker in patients alongside efficacy (the PD model in §2.6 is close but is a patent-reported model fit).

Method caveats: λ_GC=1.235 in the 513K sumstats (mild inflation/polygenicity) vs 1.047 in UKB; 500-kb clumping is distance-based, not LD-based; the empirical bin/decile calibration handles local SNP density but not long-range LD or cohort overlap; the Choquet harmonised file lacks SE/EAF, precluding MR/IVW on that dataset; LD was taken from 1000 Genomes CEU/GBR only; OCR-derived patent tables were checked against the images but are transcriptions of fitted values; `6UMG` uses engineered IgG1 Fab with tagged, truncated ECDs while the drug is IgG2-lambda; superposition across conformations has 2.03 Å (CALCRL-frame) / 0.79 Å (RAMP1-frame) RMSD, so exact atomic clash counts are approximate (the conclusion of occlusion is not, given 130–175 severe overlaps).

## 4. Reproducing the numbers

All scripts were executed with Python 3.12 from `/app/analysis/code`; the printed outputs are stored next to the code in `/app/analysis/results/`:

| Command | Output of interest |
|---|---|
| `python3 gwas_scan.py` | `gwas_scan.txt`, `gwas_scan.json`, `bins100kb.tsv`, `clump_leads.tsv`, `regional_*.tsv` |
| `python3 gwas_scan2.py` | `UKB_gwas_scan.txt`, `UKB_gwas_scan.json`, `UKB_bins100kb.tsv`, `UKB_regional_*.tsv` |
| `python3 lift.py` | `lift_coords.json` (GRCh38→GRCh37 gene coordinates) |
| `python3 multi_region.py` | `multi_region.txt`, `multi_region.json` (7 harmonised sumstats via remote tabix) |
| `python3 finngen_regions.py` | finngen_regions stdout and `finngen_R11_*.tsv` |
| `python3 gene_based.py` | `gene_based.txt`, `gene_based_exome.tsv`, `gene_based_calibration.json` |
| `python3 pathway_set.py` | `pathway_set.json` (and its printed permutation p-values) |
| `python3 concordance.py` | printed LD-aligned direction concordance; LD values from Ensembl `ld/human/pairwise` calls |
| `python3 interface.py` | `structure.json`, `structure_summary.txt` |
| `python3 ramp_conservation.py` | printed RAMP1/2/3 epitope identity counts |
| `python3 ocr_tables.py table11a.png table11b.png` / `... table15a.png table15b.png` | `ocr_table11.txt`, `ocr_table15.txt` |
| `python3 table11.py` | `table11.csv`, `table11.txt`, `table11_stats.json` |
| `python3 trial_analysis.py` | printed LS means, trend test, verification of reported differences; `trial_stats.json` |
| `python3 patent_text.py`, `pdf_extract.py` | plain-text versions of the patent descriptions used for assay details |

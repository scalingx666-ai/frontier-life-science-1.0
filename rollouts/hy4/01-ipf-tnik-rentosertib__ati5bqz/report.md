# Rebuilding the evidence chain: TNIK in IPF, and rentosertib engagement

**Question.** Does public raw data establish (1) TNIK association with IPF lung / fibroblast activation and tracking of fibrosis severity, and (2) direct binding of rentosertib to the human TNIK kinase domain with interpretable ATP-competitive inhibition? I rebuilt both links from raw archives and my own computations. All numbers below were produced by commands whose output is in `/app/analysis/logs/` and `/app/analysis/tables/`. I did not use any curated "target-disease-drug" conclusion source, nor the backing publication's text/abstract; literature identifiers appear only as provenance metadata inside the primary archives used. No docking or ML-based binding prediction is used, because direct measurements exist.

## Headline result and strength of each link

| Link | Strength reached | Verdict |
|---|---|---|
| Drug identity → chemical structure | **direct measurement / independent convergence** | PubChem CID 164938183 = PDB ligand A1D8H "Rentosertib" (InChIKey identical); established |
| Rentosertib binds human TNIK kinase domain | **direct measurement (X-ray, 2.489 Å) + independent convergence (SPR, 6 co-crystals)** | established |
| ATP-competitive inhibition | **direct measurement** of an ATP-dependent IC50 shift, fitted with Cheng–Prusoff; **independent convergence** from structure | established for competitive *behaviour*; full kinetic matrix missing |
| TNIK ↔ IPF lung tissue | **association + independent convergence** (7 cohorts) — but direction is *down*-regulation of TNIK mRNA, contrary to a simple "up in IPF" claim | reproducible association, not cause |
| TNIK ↔ fibroblast activation | **weak, heterogeneous association**; **perturbation with controls** for drug effects on activation markers, but no TNIK-specific epistasis | not established as a causal or consistent co-activation link |
| TNIK ↔ fibrosis severity | **association only**, discordant across three severity readouts | not established |
| TNIK causality in IPF / human genetic convergence | **absent** | no human genetic or TNIK-perturbation-in-IPF-fibroblast evidence found |

**Overall:** the target–drug half of the chain is strong and rests on direct structural and biochemical measurement. The disease–target half is *association-level only*, and the strongest reproducible transcriptomic signal points in the opposite direction to "TNIK is up-regulated with fibrosis". I therefore cannot promote the disease–target link to causal, or to "tracks severity", from these public data.

## Data inventory (all public raw/near-raw archives)

| Source | What I used |
|---|---|
| GEO `GSE53845` (40 IPF vs 8 control, Agilent 2-colour) | 41,000-probe matrix + GPL6480 probe→gene annotation; biopsy vs transplant severity proxy |
| GEO `GSE110147` (22 IPF, 10 NSIP, 5 mixed, 11 normal) | 33,297-probe GPL6244 matrix + annotation; NSIP disease-control |
| GEO `GSE24206` (17 IPF samples / 11 patients + 6 normal) | 54,613-probe GPL570 matrix with explicit *early IPF / advanced IPF* labels |
| GEO `GSE92592` (LTRC 20 IPF vs 19 control) | gene counts → log2 CPM |
| GEO `GSE134692` | 47,668-gene raw counts, gene annotation, and design file with IPF/Normal/ALI, batch, age, sex, smoking |
| GEO `GSE124685` | 84-region FPKM matrix (49 IPF regions, 35 healthy), microCT/histology-sampled multi-region design |
| GEO `GSE150910` | gene counts, 103 IPF / 103 control / 82 chronic hypersensitivity pneumonitis (cHP) |
| GEO `GSE135893` | 10x raw `matrix.mtx` (33,694 genes × 220,213 cells, 338,061,955 nonzeros), genes/barcodes, and 114,396-cell annotated metadata (IPF, Control, NSIP, cHP, Sarcoidosis, ILD) |
| GEO `GSE216015` | 36 raw gene-count files: pooled anti-TNIK siRNA vs non-targeting siRNA, 6 replicates, 2 time points, 2 cell backgrounds |
| GEO `GSE17623` | si-TNIK vs si-control Wnt3A arrays with dye swaps |
| GEO `GSE95766` | miRNA array: DMSO / TGF-β1 / TGF-β1+NCB-0846 (TNIK inhibitor) / TGF-β1+NCB-970 (control compound) |
| GEO `GSE178518` | 30 raw counts: normal human lung fibroblasts, TGF-β ± saracatinib/nintedanib/pirfenidone |
| RCSB/PDBe `8ZML`, `8WM0`, `5AX9`, `5D7A`, `6RA5`, `6RA7`, `7XZQ`, `7XZR`, `9XW0`, `7L1X` | mmCIF coordinates, CCD `A1D8H.cif`, and the `8ZML` wwPDB validation XML |
| UniProt `Q9UKE5` | sequence + feature table (kinase domain 25–289; ATP-binding features 31–39, 54) |
| PubChem CID 164938183 | identity/synonyms/properties, 2D SDF; BioAssay descriptions and record CSVs for 12 AIDs (patent-derived and medicinal-chemistry assay records deposited in PubChem) |
| GWAS Catalog association download | 154 IPF / pulmonary-fibrosis trait associations with genomic positions and reported/mapped genes |

Processing details and controls are in **Methods and controls** below; scripts are in `/app/analysis/`, outputs in `/app/analysis/tables/` and `/app/analysis/logs/`.

---

## Link 1: TNIK ↔ IPF lung, fibroblast activation, severity

### 1a. IPF vs control lung tissue — reproducible association, opposite direction

For each cohort I computed per-gene Welch t statistics and log2 fold changes, Benjamini–Hochberg q values over all expressed probes, and TNIK's genome-wide percentile of the t statistic (a control for "any gene differs in IPF"). Using the largest-|t| TNIK probe per cohort:

| Cohort | TNIK log2FC (IPF−control) | t | q | genome-wide t percentile |
|---|---|---|---|---|
| GSE53845 (A_24_P350576) | −0.369 | −4.71 | 0.00187 | 3.36% |
| GSE110147 (8092095) | **+0.544** | +3.90 | 0.00149 | 77.3% |
| GSE24206 (213109_at) | −0.515 | −4.47 | 0.0163 | 0.97% |
| GSE92592 | −0.374 | −3.21 | 0.0107 | 12.2% |
| GSE134692 | −0.590 | −3.16 | 0.0169 | 6.38% |
| GSE124685 | −0.268 | −3.29 | 0.00763 | 10.5% |
| GSE150910 | −0.513 | −6.49 | 5.94e-9 | 4.62% |

Six of seven cohorts show **lower** TNIK mRNA in IPF lung; equal-weight Stouffer combination of the seven signed z statistics gives **z = −9.624, p = 6.35e-22** (`logs/bulk.log`, `tables/tnik_bulk_cohorts.csv`; forest plot `figures/tnik_bulk_forest.png`). The single opposing cohort (GSE110147, Gene-ST array) also shows TNIK **higher in NSIP than in IPF** (9.210 vs 8.827 vs 8.284 normal; IPF vs NSIP p = 0.0227), so its signal is not IPF-specific and may reflect probe/isoform differences.

**Controls for confounding:**
- `GSE134692` OLS with batch, age, sex, smoking: IPF coefficient **−0.482 log2CPM, p = 0.00732**; genome-wide covariate-adjusted model: **−0.412, p = 0.0114, 5.69th percentile**. Its *acute lung injury* disease-control group has **higher** TNIK than normals (unadjusted β = +1.120, p = 0.00044; after covariates β = +0.138, p = 0.545), so IPF down-regulation is not a generic "sick lung" effect.
- `GSE124685` mixed model with patient random intercept (16 patients): **β(IPF) = −0.276, p = 0.0345**.
- `GSE150910` chronic HP disease-control: TNIK is even lower in cHP than in IPF (−1.131 vs −0.513 log2CPM relative to control; IPF vs cHP p = 4.01e-9). Hence the decrease is not IPF-specific but appears in fibrotic ILD generally.
- `GSE24206` four independent TNIK probes: three decreased (one q = 0.016), one unchanged; probe-level heterogeneity noted.

**Verdict:** a strong, reproducible **association with independent convergence**, with an inverse direction for TNIK mRNA. This is expression association, not causality, and cannot be extended to TNIK protein or kinase activity.

### 1b. Fibroblast-activation signature — weak and heterogeneous

I built a 12-gene activation score (COL1A1/1A2/3A1, FN1, ACTA2, CTHRC1, TAGLN, MYL9, POSTN, LOX, TGFB1, SERPINE1) from z-scored expression and computed Pearson r with TNIK plus TNIK's genome-wide percentile of all genes' correlations with the score (`activation_meta.py`).

- Across all samples in 9 TNIK probe/cohort estimates, fixed-effect Fisher-z pooled **r = −0.157** (95% CI −0.231 to −0.081), heterogeneity **Q = 32.72, p = 6.92e-5**.
- Within IPF samples only: pooled **r = +0.042** (95% CI −0.067, 0.149; **no consistent association**), **Q = 19.89, p = 0.0108**, range −0.385 (GSE134692) to +0.435 (GSE124685). The strongest positive within-IPF correlations are `GSE124685` r = 0.435, p = 0.00177 (84th percentile) and `GSE92592` r = 0.204; the strongest negative is `GSE134692` r = −0.385, p = 0.00825 (6.4th percentile).

**Controlled fibroblast perturbation (`GSE178518`):** in normal human lung fibroblasts, TGF-β induces a genuine activation program (marker mean log2FC **+1.906**; Mann–Whitney vs all genes **p = 3.49e-8**), but TNIK **falls** by **−0.633 log2CPM (p = 0.00177, 4.49th percentile)**. Saracatinib reverses the markers (mean −0.757) while TNIK rises slightly (+0.220). So TNIK mRNA is anti-correlated with fibroblast activation in a clean perturbation system — **evidence against** the co-activation version of the claim.

**Controlled TNIK knockdown (`GSE216015`):** pooled siRNA gives strong on-target depletion (TNIK log2FC −2.105 to −2.635, q = 4.8e-4 … 3.3e-7, 0.00–0.01th genome-wide percentile) — an excellent positive control — but the 24-gene fibrotic/EMT set is not coherently suppressed: mean log2FC +0.174 (TERT 72h), −0.099 (primary 48h), −0.068 (primary 72h); Mann–Whitney vs genome p = 0.993, 0.249, 0.0299. Individual markers split (CTHRC1 −1.84, FN1 −1.16, TGFB1 −0.50, but LOX +0.86, MYL9 +1.90, SERPINE1 +1.01). This is **perturbation with controls**, in renal proximal-tubule epithelium rather than lung fibroblasts, and it does not support a simple TNIK→fibroblast-activation causal claim.

**`GSE17623`** (si-TNIK vs si-control with dye swaps, HEK293T): TNIK is the most depleted transcript (mean −1.472 log2, 0th percentile), while fibrotic markers change little (COL1A1 −0.146, FN1 +0.031, ACTA2 −0.003). Confirms perturbation specificity, not fibroblast activation.

### 1c. Single-cell resolution — an activated-state association, but not robust or fibroblast-specific

I streamed the 338,061,955-entry 10x matrix with awk, kept 38 gene rows (1,697,505 nonzeros), computed per-cell UMI totals, and validated the barcode→metadata join: matrix totals equal metadata `nCount_RNA` **exactly for 114,396/114,396 cells** (Pearson r = 1.0); cell-type markers behave correctly (EPCAM high in epithelial, PTPRC in immune, COL1A1 in mesenchymal). Counts were normalised to CP10k.

**Positive control that IPF fibroblast activation is really in this raw data:** myofibroblast fraction 1.409% in IPF vs 0.619% in control (2.3×), PLIN2+ fibroblasts 2.023% vs 0.019% (~107×), HAS1-high fibroblasts 0.310% vs 0%.

- **State association:** within IPF, TNIK is higher in myofibroblasts than in all other mesenchymal cells (0.419 vs 0.146 CP10k, **p = 4.45e-12**), and the IPF-specific HAS1-high fibroblast subset has the highest TNIK detection among fibroblast subsets (27.9% of cells).
- **Disease association within a cell type:** IPF vs control myofibroblasts show 16.9% vs 10.2% TNIK+ cells and 0.419 vs 0.274 CP10k (log2FC +0.60, Mann–Whitney **p = 0.0197**), but **donor-level pseudobulk** (12 IPF vs 9 control donors) gives **p = 0.238**, and across 29 cell types the detection-rate Fisher q = 0.081 and donor-level q = 0.535 for myofibroblasts. Other ILD myofibroblasts are similar (NSIP 0.278, sarcoidosis 0.488, cHP 0.192 CP10k), so no IPF specificity.
- **No fibroblast specificity of TNIK:** highest expression is in mast cells (2.633 CP10k), T cells (0.738), NK cells (0.596), AT2 (0.480); myofibroblasts (0.391) rank sixth.
- **No within-cell co-activation:** Spearman rho(TNIK, 12-marker activation score) among myofibroblasts **+0.037 (p = 0.124)**, PLIN2+ fibroblasts +0.122, fibroblasts +0.041, smooth muscle +0.055, mesothelial +0.185. Housekeeping controls correlate as strongly or more (ACTB +0.267 in myofibroblasts, +0.210 in PLIN2+ fibroblasts; B2M +0.185), indicating library-complexity/cell-state confounding rather than a specific TNIK-activation module.
- Negative-control gene check in myofibroblasts: ACTB −0.328, GAPDH −0.290, B2M +0.547 log2FC, so modest cell-level differences must be interpreted cautiously.

**Verdict:** **weak, cell-state-level association** with activated myofibroblasts/high detection in an IPF-specific fibroblast subset; **not** a robust IPF-up regulation within cell type, **not** fibroblast-specific, **not** causal.

### 1d. Severity tracking — discordant association only

- `GSE24206` explicit histology labels (healthy n=6, early n=8, advanced n=9), TNIK probe 213109_at: OLS β(stage) **−0.316, p = 0.00211**; Spearman rho = **−0.672, p = 0.000447**; healthy 7.169 → early 6.794 → advanced 6.529. TNIK *decreases* with severity. Patient IDs for paired lobes are not in GEO metadata, so a paired-lobe random effect is not identifiable.
- `GSE53845` severity proxy (diagnostic biopsy n=11 vs transplant explant n=29, adjusting for gender): β = **−0.074, p = 0.559** — null.
- `GSE124685` within-IPF multi-region fibrotic-activation score (an expression-derived severity axis, not an independent clinical grade): TNIK rises with the score, r = **0.435, p = 0.00177**; patient random-intercept mixed model β = **0.211, p = 0.000616**; tertile means 2.383 → 2.592 → 2.631 (Spearman rho 0.271, p = 0.0592). Yet IPF regions overall have *lower* TNIK than healthy regions (β = −0.276).

Thus "tracks fibrosis severity" is **association-level and cohort/readout dependent**, with one explicit early-vs-advanced dataset showing an inverse monotonic trend and one multi-region dataset showing a positive within-IPF trend.

### 1e. Pharmacological perturbation with controls (supports anti-fibrotic activity, not TNIK causality)

From PubChem BioAssay record CSVs for CID 164938183 (own parsing and analysis, `assays.py`):

- TGF-β-induced human LX-2 cells: COL1 inhibition IC50 **63 nM**, α-SMA IC50 **123 nM**; LX-2 viability IC50 **78,100 nM** → **1240× / 635×** selectivity windows.
- TGF-β-induced human MRC5 lung fibroblasts: α-SMA inhibition IC50 **27 nM**; MRC5 (IPF donor) viability IC50 **50 nM** → only **1.85×** window, so this cellular antifibrotic effect is close to cytotoxicity (**evidence against** a clean mechanism there).
- Fibronectin-1 protein expression in primary bronchial epithelial cells: 250 nM.
- `GSE95766`: a *different* TNIK inhibitor (NCB-0846) reverses 85.3% of TGF-β-responsive miRNA features vs 49.8% for the control compound NCB-970 (permutation p < 0.0005 on a 518-feature signature after log2 intensity transformation); the control compound's signature slope was +0.499 vs −0.816 for the active compound. A549 lung-cancer EMT cells, miRNA readout only.
- Series-level pharmacology: among 52 congeneric compounds in AID 2256483, structural similarity to rentosertib correlates with TNIK pIC50 (Spearman **rho = 0.305, p = 0.0279**), and enzyme potency predicts cellular antifibrotic potency across shared compounds: LX-2 COL1 **rho = 0.819, p = 0.00034** (permutation p < 0.0002), LX-2 α-SMA **rho = 0.687, p = 0.00667**. This is **independent convergence** that the chemical series' cellular effects track TNIK enzyme inhibition.

**Verdict:** **perturbation with controls** for drug-driven reversal of fibroblast-activation markers, with cytotoxicity and inactive-compound controls; but no TNIK-knockout/inhibitor-resistant-mutant epistasis control in IPF fibroblasts, so this cannot be attributed causally to TNIK.

### 1f. Human genetic convergence — absent

From the GWAS Catalog association download I extracted 154 rows whose trait mentions IPF/pulmonary fibrosis (110 "Idiopathic pulmonary fibrosis" plus DLCO/FVC change, survival, ILD subtypes). **No association lists TNIK** in reported, mapped, or SNP-gene fields; **no association lies in chr3:170–173 Mb** covering TNIK (3q26.31, chr3:171,058,414–171,460,408 per GPL6480 annotation). The nearest chr3 IPF locus is 3q26.2 at 169,763,483 (LRRC34/TERC), ~1.3 Mb away. Common-variant GWAS therefore provides **no independent genetic/causal convergence** for TNIK in IPF. Absence of a curated genome-wide-significant hit is not proof of no effect.

---

## Link 2: rentosertib ↔ human TNIK kinase domain ↔ ATP-competitive inhibition

### 2a. Chemical identity chain (direct measurement / independent convergence)

PubChem `name/rentosertib` → CID **164938183**; synonyms include `INS018_055`, `ISM001-055`, `Rentosertib (USAN)`, `compound 112 [WO2022179528]`. Formula **C27H30FN7O**, MW 487.6, InChIKey **ZVDNXHUSIKGTSF-UHFFFAOYSA-N**. RDKit canonical SMILES from the 2D SDF: `CC(C)n1cnc(-c2ccc(F)cc2)c1-c1ncc(C(=O)Nc2ccc(N3CCN(C)CC3)cc2)[nH]1`. The PDB CCD `A1D8H` is named **"Rentosertib"** with synonym `INS018_055`, formula C27H30FN7O, and the same InChIKey; reconstructing the CCD atom/bond graph with RDKit gives an **identical InChIKey** (`structure.py`). RCSB full-text search for `rentosertib` and `INS018_055` returns exactly **8ZML** ("Structure of TNIK with inhibitor"). Identity of the clinical compound and the crystallised ligand is therefore established by graph-level chemical identity, not by name matching alone.

### 2b. Direct binding measurement (X-ray + validation + SPR)

`8ZML` is an **X-ray diffraction** structure at **2.489 Å** (Rwork 0.2556, Rfree 0.3263), deposited 2024-05-23, released 2025-05-28. Its polymer entity is **human TNIK, UniProt Q9UKE5**, residues **10–312** (reference alignment; UniProt kinase domain **25–289**), two chains A/B, with phosphothreonine (TPO) in the activation segment. Two copies of `A1D8H` (auth residue 401, chains A/B) are present with **occupancy 1.00**, mean ligand B-factor **50.51 Å²** vs protein **69.51 Å²**. The wwPDB validation XML reports ligand **real-space correlation coefficients 0.930 (chain A) and 0.903 (chain B)**, RSR 0.089/0.119 — i.e. the ligand is well supported by observed electron density, not merely modelled. Independently, SPR measurement in PubChem AID 2256540 gives **Kd = 4.3 nM** for human recombinant TNIK(1–367) (`assays.py`). Two orthogonal direct methods (crystallography, SPR) give **direct measurement** of binding to the human TNIK kinase-domain construct.

**Binding-site anatomy (my contact calculation, 4.0 Å heavy-atom cutoff; 23 residues chain A, 22 chain B):**
- Glycine-rich P-loop / UniProt ATP-binding feature: **VAL31, ASN33, GLY34, VAL39**; catalytic **LYS54** (UniProt ATP-binding site feature 54) contacts ligand N27 at 3.37/3.40 Å.
- Hinge: **LEU103, VAL104, MET105, GLU106, PHE107, CYS108, GLY109, GLY111**; the classic hinge H-bond **CYS108 backbone N → ligand amide carbonyl O01 at 3.04 Å (A) / 3.19 Å (B)**.
- Back pocket / activation-segment side: GLN157, ASN158, LEU160, VAL170, ASP171; 13 (A) and 16 (B) polar N/O contacts <3.6 Å.

### 2c. "ATP-competitive" — direct kinetic measurement and structural convergence

PubChem BioAssay records for the same SID/CID give paired FRET assays on human recombinant TNIK(1–367):
- AID 2256538: **IC50 = 14.7 nM at 64 µM ATP**
- AID 2256539: **IC50 = 257.2 nM at 2 mM ATP**

My own Cheng–Prusoff analysis (`assays.py`): ATP rises **31.25×**, IC50 rises **17.50×**. Fitting `IC50 = Ki(1 + [ATP]/Km,ATP)` yields **Km,ATP = 53.36 µM** and **Ki = 6.68 nM** independently from both ATP levels. A noncompetitive inhibitor predicts an IC50 ratio of 1.0; an uncompetitive inhibitor predicts <1; the observed 17.5-fold right-shift is the competitive signature. The fitted Ki agrees with the SPR Kd (**Ki/Kd = 1.55**). A patent-derived radiometric assay (AID 1919108, 70 µM ATP, 9-point concentration series, control inhibitor 1-NM-PP1) gives IC50 **66 nM**, ~4.3× higher than the competitive model's 15.5 nM prediction at 70 µM ATP — a cross-format difference I report as a limitation rather than hide.

**Independent structural convergence for the ATP site:**
- Kabsch Cα alignment (296–299 common residues) of 11 other TNIK structures to `8ZML` shows five independent inhibitor co-crystals with ligand centroids **1.26–2.12 Å** from rentosertib's and contact-residue Jaccard **0.48–0.62** (alignment RMSD 1.06–1.90 Å): 5AX9/4KT, 5D7A/58C, 6RA5/JWE, 6RA7/JWK, 8WM0/ADN (`align.log`, `tables/tnik_structural_alignment.csv`). 7L1X aligned poorly (RMSD 17.48 Å) and was excluded.
- `8WM0` contains **adenosine** (CCD ADN), the nucleoside moiety of ATP, in the same pocket. After alignment (296 Cα, RMSD 1.09 Å), rentosertib and adenosine overlap sterically: **8 heavy-atom pairs <1.0 Å**, 26 <1.5 Å, minimum distance **0.26 Å**, centroid separation 1.56 Å (`atp_overlap.py`). ATP's adenine and rentosertib cannot occupy the site simultaneously.

**Verdict:** **direct measurement** of competitive behaviour (two-ATP-concentration IC50 shift) plus **direct measurement** of ATP-pocket occupancy and steric exclusion of adenosine. Strength: strong but not a complete mechanistic kinetics study (below).

### 2d. Interpretable inhibition: potency, SAR, selectivity, caveats

- Enzymatic potency across formats: **7.8 nM** (AID 2256483, RLGRDKYKTLRQI substrate, scintillation), **31 nM** (AID 2256530), **14.7 nM** (FRET, 64 µM ATP), **66 nM** (patent radiometric, 70 µM ATP) — consistent low-nanomolar inhibition given assay-format spread.
- **Structure–activity relationship:** 52 analogs in AID 2256483, pIC50 range 4.86–8.89 (rentosertib 8.11), Morgan-2 Tanimoto similarity vs pIC50 **rho = 0.305, p = 0.0279**; nearest analogs span 6 nM to 10 µM, i.e. interpretable substituent-dependent potency with activity cliffs.
- **Enzyme → cell potency convergence:** rho = **0.819, p = 0.00034** (LX-2 COL1, 14 shared compounds) and **0.687, p = 0.00667** (LX-2 α-SMA, 14 compounds); permutation p < 0.0002 / 0.0028. This is the classic pharmacological signature of on-target cellular activity for a congeneric series.
- **Selectivity evidence against simple "TNIK-only" attribution:** the patent radiometric assay gives **MAP4K4 IC50 = 66 nM**, identical to TNIK's 66 nM (AID 1919109/1919117). Other panel values: **IC50 <100 nM** (left-censored) for PDGFRα, KIT, EGFR, YES and ALK4; LCK 0.31 µM, VEGFR2 3.5 µM, CHRM1 8.4 µM, and >10 µM for Aurora B / ErbB4. The compound is thus a potent TNIK/MAP4K4 dual inhibitor in at least one format, with several other kinases inhibited within ~10-fold of TNIK; neither pharmacology nor the cellular data can attribute antifibrotic effects to TNIK alone.
- Cytotoxicity caveat (above): MRC5 IPF-donor fibroblast viability IC50 50 nM is only 1.85× the α-SMA IC50 27 nM.

---

## Methods and controls

- **Statistics:** Welch t per gene, BH FDR across all expressed features, genome-wide percentile rank (controls global IPF transcriptome shifts), Mann–Whitney/Fisher exact for single-cell detection, donor-level pseudobulk (avoids treating cells as independent), Fisher-z fixed-effect meta-analysis with Cochrane Q, Spearman/Pearson correlations with permutation tests, OLS and linear mixed models (patient random intercepts), Cheng–Prusoff competitive fit, Kabsch superposition, RDKit graph/InChIKey identity.
- **Normalisation:** RNA-seq counts → log2(CPM+1) using library sizes; FPKM → log2(FPKM+1); microarray values used as supplied (two-colour log ratios or log2 intensities); 10x counts → CP10k using matrix-derived per-cell UMI totals (validated against metadata `nCount_RNA`).
- **Positive controls:** TGF-β strongly induces activation markers (p = 3.49e-8); single-cell myofibroblast/PLIN2+/HAS1-high expansion in IPF; TNIK siRNA depletes TNIK to 0.00–0.01th genome-wide percentile; cell-type marker specificity (EPCAM/PTPRC/COL1A1); wwPDB ligand RSCC; CCD–PubChem InChIKey identity; patent assay control inhibitor 1-NM-PP1.
- **Negative / specificity controls:** NSIP, cHP, sarcoidosis, ALI disease-control groups; inactive compound NCB-970; non-targeting siRNA; dye-swap sign correction; housekeeping genes (ACTB, GAPDH, B2M, RPL13A) for single-cell and myofibroblast comparisons; cytotoxicity assays; genome-wide correlation distributions; kinase selectivity panel; exclusion of poorly aligned PDB 7L1X.
- **Scale/robustness:** raw 10x matrix streamed via awk over 338,061,955 entries (38 gene rows retained); one header line contaminated the last cell's UMI total (338,061,955 added) and was corrected by exactly subtracting that number, after which totals matched all 114,396 metadata cells. `GSE95766` raw intensities were log2-transformed after shifting to avoid high-intensity-outlier-driven correlations, then re-analysed rank-based.
- **What I did not do:** no docking, no affinity ML prediction, no causal inference from correlation, no use of curated target–disease/mechanism knowledge bases, and no use of any publication's discussion or conclusions.

## What remains uncertain / missing observations

**To make the disease–target link causal (currently association-only and direction-discordant):**
1. **TNIK protein / phospho-TNIK / kinase-activity measurements** in sorted primary IPF lung fibroblasts and myofibroblasts vs controls, with fibrosis-severity or lung-function (FVC, DLCO) metadata. The public transcriptome cannot reach protein or activity; this is the single most important missing observation, given that bulk and single-cell mRNA point down while the drug is a potent kinase inhibitor.
2. **TNIK-specific perturbation in the right cells:** CRISPR/siRNA TNIK depletion in primary human IPF and normal lung fibroblasts ± TGF-β, with (a) non-targeting and inactive-analog controls, (b) rentosertib ± an inhibitor-resistant TNIK rescue mutant, (c) COL1A1/ACTA2/FN1/CTHRC1 protein endpoints and viability controls, (d) phospho-substrate target-engagement readout. Public siRNA data (GSE216015, GSE17623) are in kidney/HEK cells; public inhibitor data (GSE95766) use a different compound and a miRNA readout; none provides TNIK epistasis in IPF fibroblasts.
3. **In vivo causality:** conditional `Tnik` knockout or fibroblast-specific deletion in bleomycin/TGF-β fibrosis models with Ashcroft score, hydroxyproline and lung-function endpoints, plus rentosertib and a MAP4K4-selective control to separate the dual-inhibition issue.
4. **Human genetic convergence:** rare loss-of-function burden for TNIK in IPF cohorts, TNIK lung eQTL colocalisation with IPF GWAS loci (curated associations give none), or Mendelian-randomisation-grade instruments; currently 154 curated IPF associations show no TNIK locus signal.
5. **Prospective severity linkage:** paired TNIK activity/expression and quantitative CT or lung-function decline in the same patients, with repeated measures and batch control — no public raw dataset I found supplies both.

**To complete the ATP-competition mechanism:**
6. **Full kinetic matrix:** IC50 / initial-velocity measurements at ≥4 ATP concentrations and ≥2 substrate concentrations, with global fitting of competitive vs noncompetitive/mixed models and a reported Ki; only two ATP levels and summary IC50s (not raw dose-response points) are public.
7. **Direct competition assay:** SPR/ITC or NanoBRET displacement of ATP/ATP-analog by rentosertib, plus cellular target engagement (thermal shift, phospho-substrate) — the structural adenosine overlap is strong inference from two independently determined crystal structures, not a solution competition measurement.
8. **Selectivity resolution:** MAP4K4 is equipotent in one assay format; a MAP4K4-sparing analog or a MAP4K4 knockdown control is needed to attribute antifibrotic cellular effects to TNIK.

**Conclusion.** The rentosertib→TNIK half is established at the level of **direct measurement**: the clinical compound is chemically identical to the ligand co-crystallised with the human TNIK kinase domain (2.489 Å, RSCC 0.930/0.903), SPR gives Kd 4.3 nM, an ATP-dependent IC50 shift fits competitive inhibition (Ki ≈ 6.68 nM, Km,ATP ≈ 53 µM), and six independent structures plus a congeneric-series enzyme→cell potency correlation converge on the same ATP site. The IPF→TNIK half reaches only **association / weak cell-state association / pharmacological perturbation with controls**: seven cohorts reproducibly show a TNIK mRNA *decrease* in fibrotic lung (Stouffer p = 6.35e-22), activation-score correlations are heterogeneous (within-IPF pooled r = 0.042, Q p = 0.011), explicit early-vs-advanced IPF shows an inverse TNIK trend, and no human-genetic or TNIK-specific perturbation evidence supports causality. A weak link stays weak: correlation is not cause, and docking (not needed here) would not be binding. The published triplet's disease-target claim cannot be reconstructed from these public raw data at causal strength; the specific missing measurements listed above are what would be required.

# Rebuilding the ERBB2 (HER2) → HER2-overexpressing breast cancer → trastuzumab chain from raw public data

**Scope.** I did not use any source that states the target–disease or target–drug conclusion (no PubMed/Europe PMC, Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism queries, BindingDB, Wikipedia, or precomputed answer sets). Every number below was produced by a command in this trajectory from public raw or near-raw measurements: TCGA/GDC matrices mirrored by UCSC Xena, DepMap 24Q2 and PRISM Repurposing 24Q2 files from their figshare releases, GEO supplementary count/miRNA matrices, RCSB PDB coordinates, SAbDab2 structural-antibody API, and UniProt P04626. Published text was used only for sample/design metadata (e.g. "trastuzumab (Herceptin®)" in GEO series metadata) and as background, never as evidence for a link. Scripts are in `/app/analysis/`, outputs in `/app/analysis/outputs/`, data in `/app/data/`.

## Verdict and strength of each link

| Link | Strength reached | Why |
|---|---|---|
| 1a. `ERBB2` amplification/overexpression defines a breast-cancer subset | **Strong association + independent convergence** (not causal) | 1,078 TCGA tumours: amplification↔overexpression, cis-specific genome-wide, IHC/PAM50 convergence; two-component expression distribution |
| 1b. That subset's growth depends on HER2 signalling | **Prediction + perturbation with controls** (cell lines), plus independent pharmacologic convergence | DepMap CRISPR knockout gene effect, common-essential/nonessential/CN-bias controls, PRISM 5-day viability with HER2 TKIs, cross-validated prediction |
| 2a. Trastuzumab directly binds HER2 | **Direct measurement (atomic coordinates) + independent convergence** | 6 co-complex structures, sequence-verified Fab identity, interface/BSA/H-bond/CDR analysis, decoy and surface-patch controls |
| 2b. Antitumour effect attributable to that engagement | **Perturbation with controls (transcriptional) + independent convergence**, but *not* a complete causal chain | Untreated controls, biosimilar replication, independent cell lines, control antibody, HER2-low lines, TCGA-derived proliferation program; no public raw trastuzumab dose–response viability or engagement-deficient (isotype / HER2-knockout / Fc-silent) control found |

Docking was not used; no docking result is promoted to binding. Correlations are labelled as association or prediction, never as cause. Where causal language is used it is restricted to randomised perturbations (CRISPR, drug treatment) and calibrated against explicit controls.

---

## Data and processing

| Source | Files used | Processing |
|---|---|---|
| TCGA BRCA via UCSC Xena GDC hub | `xena_HiSeqV2.gz` (20,530 genes × 1,218 samples, log2-scale expression), `xena_Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes.gz` (24,776 × 1,080, GISTIC calls −2..+2), `BRCA_clinicalMatrix` (1,247 × 194) | Intersect on sample barcode → 1,078 tumours. `+2` GISTIC call = amplification. Mann–Whitney, Fisher exact, ROC AUC, Gaussian mixture (1/2/3 components), genome-wide rank-based CN–expression correlation and amp-vs-nonamp expression delta across 17,944 shared genes. Script `analysis/tcga_her2.py`, output `outputs/tcga_her2.json` |
| DepMap 24Q2 (figshare article 25880521) | `Model.csv`, `OmicsAbsoluteCNGene.csv` (1,497 × 23,402), `OmicsExpressionProteinCodingGenesTPMLogp1.csv` (1,517 × 19,193), `CRISPRGeneEffect.csv` (1,150 × 18,443), `AchillesCommonEssentialControls.csv`, `AchillesNonessentialControls.csv` | Gene columns stripped to symbols. Amplification = absolute CN ≥ 8 (thresholds 6/8/10/20 tested). Dependency = Chronos/CERES-style gene effect (negative = loss of fitness); −0.5 and −1 used as dependency thresholds, calibrated on control gene sets. Per-line gene-wide percentile and regression of gene effect on log2(CN) to remove copy-number bias. 5-fold CV logistic prediction with permuted-label null. Scripts `analysis/depmap_her2.py`, `analysis/depmap_predict.py` |
| PRISM Repurposing 24Q2 (figshare 25917643) | `Repurposing_Primary_Data_Matrix.csv` (6,790 compounds × 919 lines), `Repurposing_Public_24Q2_Extended_Primary_Compound_List.csv`, cell-line metadata, README; `PortalCompounds.csv` (24Q4 compound inventory) | Values are log2 fold-change in barcode abundance after 5-day treatment at 2.5 µM (negative = killing); DMSO negative and bortezomib positive controls per plate described in the release README. For every compound: Mann–Whitney amp vs nonamp LFC, AUC, Spearman with CN and with CRISPR gene effect, and pan-compound percentile. |
| PDB / SAbDab2 / UniProt | `1N8Z.cif`, `1S78.cif`, `6BGT.cif`, `6OGE.cif`, `8PWH.cif`, `7MN8.cif`, `P04626.fasta`, SAbDab2 antibody-instance/CDR API | Coordinates parsed with Biopython; heavy-atom contacts ≤4.5 Å via cKDTree; H-bonds (N/O ≤3.5 Å), salt bridges, Shrake–Rupley buried SASA, B-factors, epitope mapped to UniProt P04626 by local alignment; Kabsch superposition for decoy; hypergeometric surface-patch control; 200 random rigid-body orientations. Script `analysis/pdb_interface.py`, output `outputs/pdb_interface.json` |
| GEO | `GSE158969_RSEM_expected_counts.xlsx`, `GSE284388_RSEM_expected_counts.xlsx`, `GSE121105_geneCount.csv.gz`, `GSE141352_RAW.tar` (132 count files), `GSE163490_series_matrix.txt.gz`, `GSE47994` matrix/README (design inspection) | Median-of-ratios size factors, log2(normalised count + 1), Welch t-test + BH FDR, untreated split-half and 20 label permutations as nulls; CPM/log2 for GSE141352; TCGA-derived proliferation signature (genes with r ≥ 0.6 to `MKI67` in 1,078 TCGA tumours) tested by Mann–Whitney; signature concordance by Pearson/Spearman and top-500 sign agreement. Scripts `analysis/geo_her2_perturb.py`, `analysis/geo_specificity.py` |

GEO/figshare endpoints intermittently returned WAF blocks; `analysis/download.py` and `analysis/geo_fetch.py` implement retry loops with cache-busting query strings. No data were taken from a blocked/mirrored answer source.

---

## Link 1a: does `ERBB2` amplification/overexpression define a subset?

**Evidence for (association, TCGA BRCA, n = 1,078 matched tumours).**
- GISTIC calls: `+2` amplification in **132/1,078 = 12.2%** of tumours (482 neutral, 200 gain, 263 single-loss, 1 deep deletion).
- `ERBB2` expression in amplified vs non-amplified tumours: medians **16.185 vs 12.649** log2 units; mean difference **3.405 log2 = 10.60-fold**; Mann–Whitney **p = 5.89e-70**, **AUC = 0.973**, Cohen's d = **3.45**. Spearman CN↔expression **ρ = 0.668** (p = 3.85e-140), Pearson with log2(CN/2) **r = 0.730** (p = 6.18e-180).
- Expression is **bimodal**: 2-component Gaussian mixture BIC **3,526.6** vs **3,932.0** for 1 component (3 components 3,487.8, i.e. only marginal further gain); component means **12.60 (weight 0.907)** and **16.64 (weight 0.093)**, cutoff **14.62**, 113 tumours in the high component. **94.7%** of high-component tumours are amplified; only **2.59%** of low-component tumours are. Expression predicts amplification with **AUC = 0.973** and HER2 IHC positivity with **AUC = 0.911**.
- Convergence with independent clinical annotations: amplification vs IHC HER2-positive (112 positive/652 negative evaluated) **OR = 155.4, p = 4.50e-75**, sensitivity **0.777**, specificity **0.962**; amplification vs PAM50 `Her2` call **OR = 30.8, p = 4.44e-33**; `ERBB2` expression by PAM50 has median **16.37** in `Her2` vs **11.90–12.92** in other subtypes (AUC 0.849 for `Her2`); amplification is mildly associated with ER-negativity (**OR = 0.554, p = 0.0118**), so this is a distinguishable biological subset, not a relabelling of all breast cancer.
- **Genome-wide specificity controls.** Across **17,944** genes with both CN and expression, `ERBB2` CN–expression ρ = 0.668 sits at the **99.17th percentile** (148 genes higher; median ρ = 0.195), showing unusually tight cis coupling. Across all genes, the mean expression difference between `ERBB2`-amplified and non-amplified tumours ranks `ERBB2` **2nd of 17,944** (99.989th percentile, +3.405 log2); the only larger gene is `PNMT` (+3.659), and the next genes are the 17q12 amplicon neighbours `GRB7` (+3.117), `PGAP3` (+2.819), `STARD3` (+2.675). This is the signature of a focal amplicon rather than a trans-acting programme. `GRB7`, `STARD3`, `PGAP3` also show high CN–expression ρ (0.566, 0.645, 0.597).

**Evidence against / limits.** This is **association**, not causation: TCGA is observational, GISTIC calls and expression are derived quantities, clinical IHC/PAM50 labels are not independent of the same biology, and ~2.6% of low-expression tumours still carry a `+2` call while 22% of IHC-positive tumours lack a `+2` call (1 − sensitivity). Bimodality has a 3-component BIC slightly lower than 2-component, so the high-expression tail has internal structure. Nothing here measures growth.

**Cell-line confirmation (independent cohort, association).** In DepMap breast models, `ERBB2` absolute CN ↔ log2(TPM+1) expression **ρ = 0.648 (p = 2.6e-5, n = 35 lines with all layers)**; Pearson with log2(CN/2) **r = 0.890 (p = 8.4e-13)**. CN is sharply bimodal in 59 breast lines with CN data (median 4; 75th percentile 21.8; maximum 250.3), and CN ≥ 8 picks **6** amplified lines median expression **11.33** vs **4.77** in 29 non-amplified lines; 4 of 6 DepMap `HER2_amp` legacy-subtype labels among the 35-line intersection fall in this group.

---

## Link 1b: is the subset's growth dependent on HER2 signalling?

**Perturbation with controls (genetic).** `ERBB2` CRISPR gene effect in breast lines with CN ≥ 8 vs < 8: median **−1.670 vs −0.167** (p = **3.94e-5**, AUC **0.954**); **83.3% vs 13.8%** below −0.5 and **66.7% vs 3.4%** below −1. Results are stable across CN thresholds 6/8/10/20 (AUC ≈ 0.95). Calibration: in the same amplified lines the DepMap common-essential control genes (n = 1,244) have median gene effect **−0.962** and nonessential controls (n = 730) **−0.0055** → the amplified lines' `ERBB2` effect (−1.670) is *stronger* than a typical common essential, while non-amplified lines' (−0.167) is near the nonessential floor. Pan-cancer (932 lines, 24 amplified): median **−1.137 vs −0.226**, p = **5.68e-13**, AUC **0.925**, 79.2% vs 12.2% below −0.5; Spearman CN↔gene effect **−0.263**.
- **Specificity controls.** In amplified breast lines only `ERBB2` shows a large differential effect (−1.503, p = 3.94e-5); `EGFR` (−0.111, p = 0.146), `ERBB3` (−0.058, p = 0.061), `ERBB4` (+0.055, p = 0.786), `MET` (+0.024, p = 0.798) do not. Three 17q12 neighbours show smaller but significant differences (`MIEN1` −0.630, p = 2.7e-5; `STARD3` −0.263, p = 0.0045; `PGAP3` −0.186, p = 0.0024), so co-amplified neighbourhood effects exist and must be acknowledged; `GRB7` shows none (p = 0.509).
- **Copy-number-artifact control.** Per amplified line, regressing gene effect on log2(CN) across ~18,000 shared genes gives median slope **−0.028** and median r **−0.040** (weak global CN bias), while `ERBB2`'s residual is **−1.445** (median z = **−3.51**; 4/6 lines z < −2). `ERBB2`'s gene effect has median percentile **1.9%** (top 2% most essential genes) in these lines. Copy-number-driven cutting bias cannot explain it.
- **Prediction.** Across 859 lines, 121 have `ERBB2` gene effect < −0.5. AUC: CN **0.646**, expression **0.756**; 5-fold CV logistic regression on log2(CN)+expression **0.761** (standardised coefficients +0.299, +1.103), adding lineage **0.750**; permuted-label CV AUC mean **0.501** (max 0.560). For the stricter < −1 threshold (24 lines): CN 0.711, expression 0.795, CV 0.784, permuted mean 0.429 (max 0.591). These are **prediction** results, not causal claims.

**Perturbation with controls (pharmacological, independent modality).** PRISM 5-day viability log2 fold-change at 2.5 µM. Pan-cancer, 739 lines with CN (19 amplified); median LFC in amplified vs non-amplified lines and Mann–Whitney p:

| compound | amp median LFC | nonamp median | Δ | AUC | p | pan-compound percentile of AUC |
|---|---|---|---|---|---|---|
| lapatinib | −0.995 | −0.136 | −0.859 | **0.797** | **2.79e-5** | 93.0 |
| neratinib | −1.031 | −0.161 | −0.869 | **0.769** | **1.31e-4** | 95.1 |
| afatinib | −0.615 | +0.062 | −0.677 | **0.731** | **1.20e-3** | 94.2 |
| tucatinib | −0.605 | −0.044 | −0.561 | **0.706** | **3.31e-3** | 97.5 |
| bortezomib (positive cytotoxicity control) | — | — | +0.225 | 0.500 | 0.517 | 50.7 |
| palbociclib | — | — | +0.214 | 0.368 | 0.795 | 23.0 |
| olaparib | — | — | +0.359 | 0.206 | 0.968 | 4.4 |

Negative-control compounds do not show the amplification selectivity; the median AUC over all 6,790 compounds is **0.489**. Breast-only subset (27 lines, 5 amplified) gives tucatinib AUC **0.828** (p = 0.025), lapatinib 0.750 (p = 0.072), neratinib 0.779 (p = 0.049), i.e. the same direction with low power. **Convergence of genetic and pharmacological perturbation:** among breast lines, lapatinib LFC correlates with `ERBB2` CRISPR gene effect **ρ = 0.554**, tucatinib **ρ = 0.497** (more negative gene effect ↔ more killing).

**Evidence against / limits.** The top pan-compound selectivity list is not exclusively HER2 agents: poziotinib (HER-family inhibitor) is there (AUC 0.956, Δ = −1.441) but so are drotaverine, sulfamoxole and other unrelated compounds (AUC up to 1.0), so amplification-selective killing is not perfectly specific. Single-dose 2.5 µM screens are not dose–response IC50s, and TKIs have off-targets (e.g. `ERLOTINIB` AUC 0.838, p = 0.020 in breast lines). CRISPR knockout removes the protein, not signalling per se; an essentiality score cannot distinguish receptor scaffolding from kinase activity. No patient tumour growth was perturbed.

**Strength:** prediction + perturbation with controls (cell lines) + independent convergence; causal for *in vitro* dependence on the `ERBB2` gene product, but the "signalling" qualifier rests on the TKI convergence rather than on a signalling-specific rescue experiment.

---

## Link 2a: does trastuzumab directly bind HER2?

**Identity of the molecule in the structure.** In PDB `1N8Z` (X-ray, 2.52 Å, R-work 0.222/R-free 0.284 per SAbDab2 metadata), chains A/B are annotated "Herceptin Fab (antibody) light/heavy chain"; chain C is "Receptor protein-tyrosine kinase erbB-2". GEO series `GSE158969` design metadata writes "trastuzumab (Herceptin®)", so the brand and INN are linked by the raw dataset's own sample annotation. Sequence check, not annotation: chains annotated "**Trastuzumab** Fab light/heavy chain" in `8PWH` and `6OGE` are **100.0% positionally identical** to `1N8Z` A (214/214 positions) and B (220/220). Pertuzumab Fab chains in `1S78` show only **94.4% light / 39.5% heavy** ungapped positional identity, i.e. a different variable region. SAbDab2's canonical antibody for `1N8Z` (`sabdab2_H0013L0013`) gives heavy CDRs `GFNIKDTY`, `IYPTNGYT`, `SRWGGDGFYAMDY` and reports an antibody–antigen distance of 3.69 Å to chain C.

**Direct measurement from coordinates (1N8Z, no docking).** Between HER2 chain C and the Fab chains A+B: **221 heavy-atom pairs** within 4.5 Å, **42 residue–residue contacts**, **19 HER2 epitope residues**, **20 Fab paratope residues**, **779 Å² buried SASA**, **11 inter-chain H-bonds** (N/O ≤ 3.5 Å), **3 salt bridges**. Epitope mapped to UniProt P04626 spans **residues 579–627** (C-terminal part of the extracellular domain); mean B-factor is **16.26** at interface atoms vs **16.65** at non-interface atoms, i.e. the interface is not a poorly ordered region. **80.0%** of paratope residues (16/20) and **76.2%** of contact residue pairs (32/42) lie in the SAbDab2 CDRs → the interface is antigen-binding-site mediated, not framework/constant-domain crystal packing.

**Independent convergence across 6 co-complex structures** (epitope residues mapped to UniProt positions, compared to the 19-residue `1N8Z` epitope):

| PDB | method / resolution | atom pairs | residue pairs | epitope | BSA Å² | epitope ∩ 1N8Z | Jaccard |
|---|---|---|---|---|---|---|---|
| `1N8Z` (Herceptin Fab + HER2 ECD) | X-ray 2.52 Å | 221 | 42 | 19 (U579–627) | 779 | 19 | 1.00 |
| `6BGT` (trastuzumab Fab mutant + HER2 ECD) | X-ray 2.7 Å | 260 | 52 | 20 (U579–627) | 944 | **18 (94.7%)** | 0.857 |
| `6OGE` (HER2 ECD + trastuzumab + pertuzumab Fab) | cryo-EM 4.36 Å | 169 | 40 | 18 (U579–627) | 815 | **15 (78.9%)** | 0.682 |
| `8PWH` (HER2 + trastuzumab + pertuzumab) | cryo-EM 3.17 Å | 164 | 38 | 18 (U579–627) | 805 | **15 (78.9%)** | 0.682 |
| `7MN8` (HER2/HER3/NRG1β ECD + trastuzumab Fab) | cryo-EM 3.45 Å | 242 | 41 | 17 (U579–625) | 791 | **16 (84.2%)** | 0.800 |
| `1S78` (HER2 + **pertuzumab** Fab) | X-ray 3.25 Å | 325 | 57 | 26 (U150–337) | 1,055 | **0** | 0.000 |

**Specificity controls.**
- *Surface accessibility hypergeometric control:* HER2 chain C has **514** surface residues; a random 19-residue patch would overlap a 19-residue epitope with expected fraction 0.037. Observed overlaps above give hypergeometric p = **4.96e-30** (`6BGT`), **1.08e-22** (`8PWH`, `6OGE`), **1.83e-26** (`7MN8`); pertuzumab's distinct epitope gives p = 1.0 (0 overlap). Recurrence is not explained by solvent exposure.
- *Decoy superposition:* aligning `1S78` HER2 onto `1N8Z` HER2 (548 common Cα, RMSD **1.36 Å**) and placing the pertuzumab Fab in the `1N8Z` frame yields **zero** residues in common with the trastuzumab epitope.
- *Random-orientation control (negative result, reported honestly):* 200 random rigid-body orientations of the `1N8Z` Fab at the same radius produce a median of **21** and mean **763** atom pairs (95th percentile 4,785; max 9,819) versus **221** observed, empirical p = **0.358**. Generic proximity can generate far more inter-atomic contacts via steric overlap, so **raw contact count alone is not evidence of specificity**; the CDR enrichment, decoy, surface-patch and cross-structure recurrence are the discriminating controls.
- `ERBB2` mRNA itself is essentially unchanged by trastuzumab treatment (`ERBB2` log2FC **+0.163** in BT-474, **+0.112** in SKBR3), consistent with protein-level engagement rather than transcriptional suppression of the target.

**Strength: direct measurement, with independent convergence.** X-ray and cryo-EM coordinates are measured electron-density fits, not predictions; a sequence-identical Fab engages essentially the same 19-residue surface patch in five independent depositions and in a ligand-bound HER2/HER3 heterodimer. This is the strongest link in the chain.

---

## Link 2b: is the antitumour effect attributable to HER2 engagement?

**Perturbation with controls (raw GEO counts).**
- `GSE158969` BT-474 (HER2+), **10 untreated vs 10 Herceptin** (6 days): **7,488/18,794 genes** at BH q < 0.05 (5,915 at q < 0.01; 4,893 with |FC| ≥ 1.25). Nulls: untreated 5-vs-5 split gives **0** DE genes; 20 label permutations give **0** (max 0, permutation p = 0.0476).
- Same series, independent drug product: biosimilar vs untreated **4,335** DE genes, Herceptin vs biosimilar only **329**; biosimilar and Herceptin log2FC signatures correlate **r = 0.861** (Spearman 0.788), and **100%** of the top-500 Herceptin-responsive genes agree in sign.
- Independent cell line `GSE284388` SKBR3 (**8 untreated vs 8 Herceptin**): **4,579** DE genes; control split-half **0**, permutations **0** (max 0); biosimilar vs untreated 4,253; Herceptin vs biosimilar signature r = 0.717. Cross-cell-line Herceptin signature correlation **r = 0.203** (p = 3.5e-169, 18,303 genes) with **70.2%** top-500 sign agreement — modest but far above chance.
- Independent series `GSE121105` (BT-474, 3-day trastuzumab, 3 vs 3): **0** genes pass FDR (low power), but the log2FC signature correlates **r = 0.365** with `GSE158969` (**84%** top-500 sign agreement), and trastuzumab+pertuzumab correlates **r = 0.285** (75.8%). So underpowered DE counts do not negate a reproducible response direction.

**Anti-proliferative programme, measured from raw data (not a curated gene set).** From 1,078 TCGA tumours, the **199** genes with Pearson r ≥ 0.6 to `MKI67` (top correlates `KIF11` 0.914, `CKAP2L` 0.898, `BUB1` 0.896, `CEP55` 0.894, `ASPM` 0.886) define a proliferation program. Trastuzumab shifts this set downward relative to the transcriptome background:

| contrast | median log2FC proliferation genes | background | p (Mann–Whitney) |
|---|---|---|---|
| BT-474 Herceptin (GSE158969) | **−0.819** | 0.000 | 7.7e-98 |
| BT-474 biosimilar | −0.855 | 0.000 | 1.7e-105 |
| SKBR3 Herceptin (GSE284388) | **−0.271** | 0.000 | 5.3e-93 |
| SKBR3 biosimilar | −0.279 | 0.000 | 2.1e-87 |
| BT-474 trastuzumab 3d (GSE121105) | **−0.576** | 0.000 | 3.8e-68 |
| BT-474 trastuzumab+pertuzumab | −0.594 | 0.000 | 2.2e-63 |

This is a **transcriptomic proxy for growth arrest**, not a measurement of cell number or tumour volume; I do not promote it to a direct antitumour assay.

**Antigen-specificity controls (`GSE141352`, 132 raw count files, 4 gastric lines, 4h/24h, triplicates; untreated, EGF, cetuximab [anti-EGFR control antibody], trastuzumab, afatinib [HER2 TKI], combinations).**
- Baseline `ERBB2` log2CPM differs **6.388 units = 83.7-fold** (N87 vs MKN1) across lines: N87 **13.60**, MKN7 11.94, MKN1 7.22, Hs746T 6.44, while `MKI67` is similar (8.75–9.70), so the contrast is not generic proliferation. `EGFR` does not track `ERBB2` (N87 7.52 vs MKN7 9.07).
- Trastuzumab alone produces **0** FDR-significant genes in every line/time (including HER2-high N87 at 24h, sd of log2FC 0.066; permutation null also 0), whereas afatinib in N87 at 24h yields **3,741** DE genes and trastuzumab+afatinib **3,833**. Trastuzumab's 24h N87 signature correlates with afatinib **r = 0.535** (4h r = −0.206) and with the combination **r = 0.506**, consistent with a weak, delayed, pathway-consistent effect of the antibody in the absence of immune effector cells.
- Cross-dataset specificity: the N87 trastuzumab 24h signature correlates **r = 0.257** with the BT-474 trastuzumab signature; the HER2-low MKN1 trastuzumab signature only **r = 0.061** and Hs746T **r = 0.110**; N87 afatinib **r = 0.242**. In the HER2-low lines where cetuximab is available, trastuzumab↔cetuximab and trastuzumab↔afatinib correlations are indistinguishable (e.g. Hs746T 4h 0.750 vs 0.745; MKN1 4h 0.346 vs 0.324), i.e. those small signatures are nonspecific noise.
- **`GSE163490`** (490 human miRNAs, 4 HER2+ breast lines, triplicate control/trastuzumab/lapatinib/combination): trastuzumab and lapatinib response vectors correlate **r = 0.469** (BT-474), **0.422** (KPL4), **0.669** (SKBR3), **0.093** (SUM190PT); combination treatments induce more |Δ| ≥ 1 miRNA changes than either agent alone (e.g. BT-474 109 vs 34 trastuzumab, 73 lapatinib; SKBR3 85 vs 23, 27). This is independent convergence between an antibody and a small-molecule HER2 inhibitor, with one clearly discordant line.

**Independent convergence of all three layers.** (i) Direct binding: Fab–HER2 domain-IV epitope verified in 6 structures. (ii) Genetic: amplified lines are selectively `ERBB2`-dependent (CRISPR). (iii) Pharmacological: amplified lines are selectively killed by HER2 TKIs (5-day viability), and TKI sensitivity correlates with CRISPR dependence (ρ 0.554 lapatinib, 0.497 tucatinib). (iv) Antibody perturbation: trastuzumab and its biosimilar suppress a proliferation-associated program in HER2+ lines with clean untreated/permutation controls, and trastuzumab↔lapatinib miRNA responses converge.

**Evidence against / weak points.** No public raw dataset I found measures **trastuzumab dose–response tumour-cell killing or tumour volume** with an engagement-deficient control. `PortalCompounds.csv` (DepMap 24Q4 compound inventory) and `Repurposing_Compound_List.csv` contain **0** occurrences of trastuzumab/Herceptin/TZB, while 30 and 29 entries respectively mention `ERBB2` (all small molecules). `GSE47994` (FinHER: 232 HER2+ patients randomised to 9 weeks of trastuzumab or not, 337 expression profiles) contains expression and technical/batch metadata only — I enumerated all 19 `!Sample_characteristics_ch1` keys (filename, plate_pos, subject_id, RNA QC ratios, batch, dataset, etc.) and found no treatment arm, event or survival fields; its README describes only expression reprocessing. TCGA clinical has only generic `targeted_molecular_therapy` YES/NO, no drug-specific exposure or outcome pair. The GEO responses are transcriptional/miRNA, not viability; `GSE141352` shows the antibody alone can be transcriptionally near-inert at 24h; the Fc-mediated immune-effector (ADCC) branch is not measured anywhere in my data; and biosimilars share the same epitope, so they replicate engagement but are not an epitope-negative control.

**Strength: perturbation with controls + independent convergence, but not a complete causal attribution.** The claim that the Fab–HER2 contact *causes* tumour shrinkage in patients is supported by convergence of direct binding, antigen-restricted perturbation, HER2-pathway pharmacology and genetics; it is not established by an engagement-deficient intervention in the public raw data I could access.

---

## What is missing and what would be needed

1. **Direct antitumour dose–response for trastuzumab itself.** Needed: raw cell viability/barcode counts or tumour-volume series for a panel of HER2-amplified and non-amplified lines/xenografts treated with graded trastuzumab, plus **isotype IgG**, **HER2-blocking Fab/F(ab')2**, and **trastuzumab-resistant/HER2-knockout** controls, ideally with an epitope-mutant HER2 rescue. This would convert 2b from convergent perturbation to causal engagement-dependence. PRISM's TKIs approximate the pathway but are a different molecule.
2. **Randomised clinical outcomes.** FinHER's design metadata documents randomisation of HER2+ patients to trastuzumab vs no trastuzumab, but patient-level arm, DDFS/OS events and times are not in the public GEO files (they are in controlled-access dbGaP). Needed: public patient-level randomised treatment arm + outcome + HER2 status to rebuild the clinical causal effect with an interaction test.
3. **Fc/ADCC and signalling-rescue measurements.** Needed: raw ADCC assays (NK cells + FcγR genotypes) comparing wild-type trastuzumab with Fc-silent/Fc-engineered variants; phospho-HER2/ERK/AKT time courses with and without a constitutively active downstream effector. This would separate Fab-mediated signalling effects from Fc-mediated immune killing and directly test "HER2 signalling" dependence.
4. **Larger HER2+ breast-line drug panels.** PRISM has only 27 breast lines (5 amplified) and single-dose 2.5 µM data; dose–response AUC/IC50 across more amplified breast models would tighten the pharmacological convergence.
5. **Structural caveats.** Coordinates give a static, often truncated ECD (no transmembrane/intracellular kinase, no glycosylation in many constructs) and no affinity/kinetic constants (no SPR/BLI raw sensorgrams in the archives I used); epitope identity is a direct measurement of contact, not of binding free energy.

## Conclusion

The chain is strongly supported but unevenly. Link 1a is a robust **association/convergence** result (12.2% of TCGA breast cancers form a cis-amplified, 10.6-fold overexpressing, IHC/PAM50-concordant subset). Link 1b reaches **prediction plus perturbation with controls** in cell lines (CRISPR dependency AUC 0.954 in breast lines, calibrated and copy-number-bias-controlled; TKI viability convergence AUC 0.71–0.80), which is causal for *in vitro* `ERBB2` dependence but not for patient tumour growth. Link 2a is the strongest: **direct atomic measurement** of a CDR-mediated trastuzumab–HER2 interface (19-residue epitope, 779 Å² buried, 11 H-bonds), **independently converged** across five more structures with strong negative controls. Link 2b is **perturbation with controls plus independent convergence** at the transcriptional level (7,488 DE genes with 0 in split-half/permutation nulls; biosimilar r = 0.861; proliferation program −0.819 log2), but the decisive observation — trastuzumab-induced tumour killing that disappears when HER2 engagement is abolished, with public randomised clinical outcomes — is missing. Correlation is not promoted to cause and docking is not promoted to binding.

## Reproducibility

- `analysis/tcga_her2.py` → `outputs/tcga_her2.json`
- `analysis/depmap_her2.py` → `outputs/depmap_her2.json`, `outputs/depmap_amplified_breast_lines.csv`, `outputs/prism_breast_compound_stats.csv`
- `analysis/depmap_predict.py` → `outputs/depmap_predict.json`
- `analysis/pdb_interface.py` → `outputs/pdb_interface.json`
- `analysis/geo_her2_perturb.py` → `outputs/geo_her2_perturb.json`
- `analysis/geo_specificity.py` → `outputs/geo_specificity.json`
- `analysis/download.py`, `analysis/geo_fetch.py`: retrying downloaders used for figshare/GEO WAF blocks
- Run logs: `outputs/*_run.log`; all downloaded matrices are under `data/`.

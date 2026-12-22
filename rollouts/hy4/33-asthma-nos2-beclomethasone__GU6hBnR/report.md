# NOS2 in asthma, and beclomethasone engagement: evidence rebuilt from raw data

## Verdict up front

| Link | Grade reached | Conclusion |
|---|---|---|
| Disease → NOS2 | **Association + modest prediction, with independent convergence** (two airway-brushing cohorts, transcriptome-wide FDR in one, Th2/inflammatory-state coupling, placebo-controlled ICS perturbation of NOS2 mRNA). **Not causal and not functional-role evidence.** | NOS2 is a reproducible, airway-epithelial, Th2-linked state/severity-associated transcript, but specificity is incomplete and no NOS2-specific perturbation or valid genetic instrument separates function from biomarker. |
| NOS2 → beclomethasone | **Indirect transcriptional / inflammatory-pathway modulation only. No direct engagement.** Direct measurements exist for *other* human proteins (GR/NR3C1, ADGRG3/GPR97); the closest NOS2 enzyme assay is negative in mouse iNOS. | Full chain is **not supported**. The drug engages a glucocorticoid program; a related inhaled corticosteroid can secondarily lower NOS2 expression. No purified human NOS2 binding/activity measurement or human NOS2–drug structure exists in the public raw data examined. |

The two links must not be combined: even a strong disease–target association plus a strong glucocorticoid-response signature does not identify NOS2 as a beclomethasone target.

## Data used and processing

All primary downloads are under `/app/data/`; scripts and intermediates under `/app/analysis/`. Quantitative statements below are outputs of those scripts (saved as `*_output.txt`, `*.json`, `*.csv`).

- **Airway transcriptomes.** `GSE43696_series_matrix.txt.gz` (108 fresh bronchial epithelial brushings, 41,000 probes, GPL6480 annotation): 20 controls, 50 moderate, 38 severe asthma. `GSE4302_fixed.gz` (118 arrays, 54,675 probes, GPL570 annotation; the distributed series matrix had a damaged 3,879-byte prefix, so a repaired gzip was used): 42 asthmatic-at-baseline, 28 healthy, 16 smoker, 19 after fluticasone/Flovent, 13 after placebo. Both are RMA/log2 series matrices; metadata supplied only group/subject labels. Scripts: `analyze_GSE43696.py`, `analyze_GSE4302.py`, `check_GSE4302_controls.py`.
- **Subject pairing in GSE4302.** Sample titles (`01SAGEA` / `01SAGEA2`, etc.) were normalized to a subject key by uppercasing and stripping the trailing `2`; every post-treatment sample was matched to its own baseline (32 pairs: 19 fluticasone, 13 placebo; no unmatched post samples). Within-subject change = post minus baseline. Arm baseline balance and substudy composition (SAGEA / GOBMUC / SMOKE / EXPLANTH) were checked explicitly.
- **Gene mapping.** GPL6480 `Gene symbol` and GPL570 `Gene symbol` fields; NOS2 → `A_23_P502464` and `210037_s_at` respectively. Multi-probe genes were z-scored across samples then averaged for covariate/gene-set use; the single NOS2 probe's untransformed log2 intensity was used for all primary NOS2 contrasts. NOS1/NOS3 probes served as isoform controls; PTPRC/EPCAM as immune/epithelial composition controls; POSTN/CLCA1/SERPINB2 as a Th2 composite.
- **Genetic/instrumental data.** GWAS Catalog v2 association records (`gwas_catalog_NOS2_counts.json`), harmonised GRCh38 asthma summary statistics `GCST90476024` (36,823 cases / 398,278 controls; 435,101 European-ancestry individuals, 44.3M imputed SNPs) read by tabix; NOS2 gene body plus 50-kb flanks (chr17:27,705,283–27,850,758); three NOS2/FeNO candidate instruments with Wald-ratio MR (`nos2_variant_mr.py`); GTEx v8 lung eQTLs for ENSG00000007171.16 matched to the same GWAS (`gtex_nos2_eqtl.py`).
- **Compound perturbation signatures.** LINCS/SigCom raw CD-coefficient TSVs: 18 beclometasone and 144 beclomethasone-dipropionate (BDP) signatures (162 files in `/app/data/lincs_sigs/`), plus 8 compound consensus means (`analyze_lincs.py`, `download_lincs_sigs.py`). Metadata gave cell line, dose, time, and batch.
- **Chemistry / structures / assays.** PubChem compound records for CID 20469 (beclomethasone, C22H29ClO5, InChIKey `NBMKJKDGKREAPL-DVTGEIKXSA-N`) and CID 21700 (BDP, C28H37ClO7, `KUVIULQEHSCUHY-XYWKZLDCSA-N`), 3D SDFs, and raw PubChem BioAssay assay summaries and CSVs (`analyze_pubchem_assays.py`). RCSB PDB entries with human NOS2 (UniProt P35228), chemical-component records, and coordinates `3E7G.pdb`, `7D76.pdb`; RDKit Morgan fingerprints (radius 2, 2048 bits) and AutoDock Vina (`chem_similarity.py`, `prep_docking.py`, `dock_vina.py`, `analyze_7D76.py`).

**Statistical methods and controls used:** Welch t, Mann–Whitney U, label permutation (10,000/20,000 draws), Benjamini–Hochberg FDR across all probes, Spearman and partial-residual Spearman correlation, OLS/ANCOVA with age, sex, PTPRC/EPCAM or baseline-value adjustment, repeated 5-fold × 20 stratified logistic-regression cross-validation (AUC), paired within-subject change tests, transcriptome-wide rank/p-value placement of NOS2 among all probes, isoform and smoking controls, positive-control glucocorticoid genes (FKBP5, TSC22D3), dose-response models with cell/time/batch fixed effects, GR-signature concordance/AUC, InChIKey identity matching, and crystal-ligand-defined docking with co-crystal ligands and other steroids as comparators.

---

## Link 1: NOS2 and asthma airway inflammation / state / severity

### Evidence for an association

**Cohort 1 (GSE43696).** NOS2 log2 means: control 9.2262, moderate 10.1861, severe 10.6280.

| Contrast | Mean log2 difference | Cohen d | Welch p | MWU p |
|---|---|---|---|---|
| severe − control | 1.4018 | 0.868 | 0.003525 | 0.002045 |
| moderate − control | 0.9599 | 0.630 | 0.02897 | 0.01375 |
| severe − moderate | 0.4419 | 0.299 | 0.1727 | 0.3306 |
| all asthma − control | 1.1507 | 0.734 | 0.008194 | 0.002757 |

- Permutation test for severe − control: observed 1.4018, two-sided p = 0.003200.
- Adjusted OLS (`NOS2 ~ severe + moderate + age + female`): severe β = 1.4555, p = 0.001232; adding PTPRC_z and EPCAM_z leaves severe β = 1.4333, p = 0.00220 — so the signal is not explained by age, sex, or crude immune/epithelial composition.
- Transcriptome-wide severe-vs-control: 7,359 / 41,000 probes p < 0.05, 1,447 q < 0.05; NOS2 p = 0.003525, **q = 0.0710**, p-rank 2,034 — suggestive but not FDR-significant in this cohort.
- Th2/inflammatory coupling: NOS2 vs Th2 composite (POSTN/CLCA1/SERPINB2 z-mean) Spearman ρ = 0.6286, p = 3.23e−13; partial-residual ρ = 0.6081, p = 2.95e−12 after group, age, sex, PTPRC, EPCAM. Individual ρ: POSTN 0.6201, CLCA1 0.5885, SERPINB2 0.5316. NOS2 does not track PTPRC (ρ = −0.0507, p = 0.602) or EPCAM (ρ = −0.1464, p = 0.130), arguing against a simple infiltration/epithelial-fraction artifact; IL6 is negatively correlated (ρ = −0.2320, p = 0.0157), so this is a Th2-ish rather than generic inflammatory signal.
- **Prediction:** single-probe NOS2 logistic regression, repeated 5×20-fold stratified CV: severe-vs-control AUC 0.754 (sd 0.150), asthma-vs-control AUC 0.716 (sd 0.154). Modest, with wide fold-to-fold spread — diagnostic-biomarker-like, not a mechanism.

**Cohort 2 (GSE4302), independent convergence.** NOS2 log2 means: healthy 5.6483, asthma baseline 5.9346, smoker 5.8484, fluticasone 5.7721, placebo 6.0411.

- Asthma baseline − healthy: +0.2863, d = 1.134, Welch p = 6.45e−6, MWU p = 4.70e−5.
- Transcriptome-wide asthma-vs-healthy: 10,192 p < 0.05, 612 q < 0.05; **NOS2 q = 0.00578**, p-rank 61 of 54,675 — a genuinely transcriptome-wide-significant replication.
- NOS2 vs Th2 composite: ρ = 0.6897, p = 4.38e−7 within asthmatics; ρ = 0.5205, p = 2.80e−7 across all baseline groups.
- Isoform controls: NOS1 asthma−healthy diff −0.0514 (p = 0.736), NOS3 +0.1716 (p = 0.430); PTPRC p = 0.617, EPCAM p = 0.531. The signal is NOS2-selective among NOS isoforms.
- Restricted to the SAGEA substudy (35 asthma, 15 healthy): diff 0.3225, p = 4.82e−5 — so the cohort result is not driven only by mixing substudies.
- **Placebo-controlled drug perturbation of NOS2 expression (fluticasone, not beclomethasone):** 32 baseline-matched subject pairs, baseline arm balance p = 0.650. Mean ΔNOS2 = −0.1840 (fluticasone) vs +0.1363 (placebo), difference −0.3203 log2; Welch p = 0.001603, MWU p = 0.003132, permutation p = 0.001450; within-arm Flovent paired p = 0.007632, placebo p = 0.0678; ANCOVA on post value adjusting baseline: arm β = −0.3038, p = 0.001665. 14/19 fluticasone and 4/13 placebo subjects decreased. Positive controls in the same paired analysis: FKBP5 Δz = +1.477 (p = 2.93e−8), TSC22D3 Δz = +0.638 (p = 0.00330), SERPINB2 Δz = −0.854 (p = 4.80e−5), CLCA1 p = 0.0144 — i.e. a bona fide glucocorticoid/Th2 pathway response accompanies the NOS2 mRNA change. Transcriptome-wide Δ-drug vs Δ-placebo: 3,309 p < 0.05, 50 q < 0.05, NOS2 p-rank 288 with **q = 0.303**; NOS2 is a real but not top-tier or FDR-surviving member of a broad response.

### Evidence against specificity, severity and causality

- **Smoking is a confounder for specificity:** smoker − healthy = +0.2001, d = 1.259, p = 0.000161, MWU p = 0.000423; asthma − smoker = +0.0862, p = 0.1455 (MWU p = 0.492). NOS2 is therefore not asthma-specific as a transcript; it rises with another airway irritant/inflammatory exposure.
- **Severity gradient is weak:** severe − moderate in GSE43696 is not significant (p = 0.1727), and the adjusted severe coefficient (1.433) vs moderate (0.870) is a continuous trend, not a clean severity threshold. GSE4302 has no severity labels.
- **Substudy heterogeneity:** GOBMUC asthma (n = 7) vs GOBMUC healthy (n = 11) diff 0.1062, p = 0.369; the strong GSE4302 result is concentrated in the larger SAGEA/SMOKE comparison. FDR disagreement between cohorts (q = 0.0710 vs q = 0.00578) is consistent with platform/cohort/batch differences.
- **No genetic support.** GWAS Catalog v2: 59 NOS2-mapped associations, **0 asthma**; 3,236 asthma associations overall, with NOS2-region traits mostly psoriasis, ankylosing spondylitis, inflammatory bowel disease, FeNO and NOS2 protein levels. In GCST90476024, the NOS2 ±50-kb window contains 1,026 SNPs, min p = 0.001305 (Bonferroni p = 1.0), mean χ² = 1.0426 — no regional asthma signal. Three candidate NOS2/FeNO instruments (rs2297518, rs2531870, rs944722) give Wald-ratio asthma p = 0.677, 0.761, 0.914. GTEx v8 has 10 NOS2 lung eQTLs; 9 matched the GWAS, and the smallest asthma p among them was 0.2104. There is thus no valid instrument, no colocalizable locus, and no Mendelian-randomization support.
- **Correlation is not rescued by more statistics.** The Th2 composite correlation survives covariate adjustment, but NOS2 could be a downstream readout of IL-13/type-2 signaling, steroid exposure, or epithelial state; no NOS2-specific intervention with inflammatory readouts exists in the data analyzed. Drug-induced NOS2 mRNA change (GSE4302) is a perturbation *of the inflammatory state*, not of NOS2 function, and is downstream of GR activation, so it cannot distinguish a driver from a biomarker.
- **Signature-level check argues against a simple drug-reversal story.** Collapsing GSE43696 severe-vs-control t-statistics to 19,554 symbols and intersecting 11,935 with LINCS CD consensus: BDP consensus vs disease t has Pearson r = +0.0966 (p = 3.86e−26), i.e. weakly *concordant*, not reversing; overlap of top-500 disease-up with top-500 BDP-down is 20 (hypergeometric p = 0.618), mean drug-CD percentile of disease-up genes = 0.552, MWU-for-lower p = 0.99998. (Cross-platform, immortalized-cell-line comparison — weak, but directionally unhelpful to the proposed chain.)

### Grade for link 1

**Association + prediction + independent convergence**, with one placebo-controlled *expression* perturbation. **Not perturbation-with-controls of NOS2, not causal/direct measurement.** NOS2 is specifically *NOS2-isoform* and *Th2-state* associated, but not specifically asthma-associated, and its severity link is modest.

**Missing observation:** a NOS2-specific perturbation with controls in human airway epithelium or a relevant asthma model — CRISPRi/knockout or a selective inhibitor plus rescue — with inflammatory phenotypes (eosinophilic/Th2 markers, exhaled or culture NO, epithelial barrier/mucus readouts), alongside NOS1/NOS3 selectivity and an inert-compound control; alternatively strong cis-eQTL/pQTL instruments for NOS2 with asthma GWAS colocalization. None of the above is available in the examined public raw data.

---

## Link 2: does beclomethasone directly engage human NOS2?

### Evidence that the drug engages a glucocorticoid transcriptional program

LINCS/SigCom raw CD signatures (8 compound consensus signatures over 12,327 genes):

- BDP consensus vs dexamethasone consensus: Pearson 0.6286, Spearman 0.5262; GR-top-100 AUC 0.9694 (MWU p = 2.85e−59); top-500 overlap with dexamethasone 234/500 (hypergeometric p = 5.26e−208). Beclometasone (parent alcohol) consensus is much weaker (Pearson 0.1456, GR100 AUC 0.6213).
- BDP consensus NOS2 CD = −0.000134 (percentile 0.4577), whereas FKBP5 = 0.01353 and TSC22D3 = 0.01849.
- Raw BDP n = 144 across 12 doses, 3 times, 16 cell lines: NOS2 mean −0.000134, only 69/144 negative, t-test p = 0.727, Wilcoxon p = 0.800, sign p = 0.677, dose-Spearman p = 0.776; fixed-effect `NOS2_cd ~ logdose + C(cell) + C(hours) + C(batch)` logdose β = 0.000346, p = 0.467 (24-h REP dose series p = 0.510). By contrast FKBP5 p = 3.17e−16 and TSC22D3 p = 8.44e−17, with GR-gene CD percentiles ≈0.745/0.780. Raw beclometasone (n = 18): NOS2 p = 0.163.
- So in these cell lines the drug clearly engages GR output but does **not** change NOS2 transcript detectably or dose-dependently. Absence of an expression change is not evidence of absence of binding, but it removes direct transcriptional repression of NOS2 as the mechanism.

**Direct measurements exist for a different human receptor.** PubChem BioAssay raw CSVs: beclomethasone is Active, full agonist, pKi_min = pKi_max = 8.4 for human GR in AID 1346849 (42 rows, 39 Active); BDP is Active with AC50 = 6 nM in a cell-free human NR3C1 binding assay AID 1961807 (1,105 rows, 84 Active). Across 983 GR-gene-target (GeneID 2908) assays, beclomethasone overlaps 4 AIDs and BDP 3. RCSB entry 7D76 contains chemical component GXR whose formula (C22 H29 Cl O5) and InChIKey (`NBMKJKDGKREAPL-DVTGEIKXSA-N`) are identical to CID 20469 beclomethasone; its chain-R polymer entity is human `Adhesion G protein-coupled receptor G3; GPR97` (UniProt Q86Y34). Ligand-to-chain-R minimum distance 3.092 Å, 8 unique residues and 23 atom contacts <4 Å, versus 22.56 Å to the G-protein chains. This is a **direct structural measurement of beclomethasone bound to ADGRG3/GPR97**, not to NOS2, and must not be re-labelled as NOS2 engagement.

### Evidence against direct human NOS2 engagement

- **No direct human NOS2 assay with the drug.** PubChem assay summaries contain 1,780 unique AIDs for CID 20469 and 819 for CID 21700; the 193 assays annotated with human NOS2 GeneID 4843 have **zero overlap** with either set. By contrast the GR overlap is 4 and 3 AIDs respectively. Thus no public raw binding/activity measurement of beclomethasone or BDP on human NOS2 was found.
- **Closest direct enzymatic observation is negative, in mouse iNOS.** AID 625160 (`DRUGMATRIX: Nitric Oxide Synthase, Inducible (iNOS) enzyme inhibition`, target UniProt P29477) includes CID 20469: outcome Unspecified / "Not active", comment "Inhibition < 50% @ 10 uM and thus dose-response curve not measured" for both IC50 and Ki standard types; CID 21700 is absent. Caveat: all 1,742 compound rows in that deposited table are Unspecified with the same comment and there are no numeric dose-response or positive-control values, so this is a weak negative single-concentration screen, not a human NOS2 measurement.
- **No human NOS2–drug structure.** RCSB full-text search on P35228 returns 17 PDB entries; their 51 non-polymer ligand instances comprise 15 unique components (ARG, AT2, CA, FAD, FMN, GOL, H2B, H4B, HEC, HEM, IMD, ITU, S71, SO4, ZN), with **no** component whose InChIKey matches beclomethasone or BDP. Maximum Morgan-fingerprint Tanimoto to any human-NOS2 ligand is 0.13095 for CID 20469 (best: AT2 from 3E7G) and 0.15556 for CID 21700 (best: AT2); medians 0.0686 and 0.0741. The steroid scaffold is chemically distant from the known iNOS oxygenase-site ligands.
- **Docking is only a prediction, and I do not promote it.** Using the AT2 co-crystal site in human iNOS oxygenase domain 3E7G chain A (24 Å box centered on the AT2 ligand centroid) with Vina exhaustiveness 16: AT2 −8.177, S71 −9.956, ITU −3.823, BDP −7.935, beclomethasone −8.197, dexamethasone −8.439 kcal/mol. Steroids score in the same band as the co-crystal ligand and each other, so score magnitude cannot discriminate binders from non-binders; no concentration-response, no selectivity, no saturation, no structural density. This is a weak computational prediction only.
- **The observed NOS2 mRNA change is indirect and from a different drug.** In GSE4302, fluticasone lowers NOS2 vs placebo (Δ difference −0.3203, p = 0.00160, FDR q = 0.303) while FKBP5/TSC22D3 rise and Th2 markers fall; that is consistent with GR-dependent transcriptional and inflammatory-pathway modulation of the NOS2 gene. LINCS BDP does not reproduce even that expression change in its cell lines, and a GR-binding event or downstream rescue cannot be promoted to target engagement.

### Grade for link 2

**Indirect transcriptional / inflammatory-pathway modulation is supported** (robust GR program, GR/GPR97 direct measurements, ICS-placebo effect on NOS2 mRNA for a related corticosteroid). **Direct engagement of human NOS2 is not established** and is weakly contradicted by the mouse iNOS single-concentration negative and by the absence of any human NOS2–drug structure or assay.

**Observation needed for a stronger claim:** a direct measurement on purified human NOS2 (P35228, full-length or oxygenase domain) — SPR, ITC, MST, native MS, thermal shift, or chemical proteomics showing saturable binding — plus a concentration-response of NOS2 enzymatic activity (NO production / L-arginine turnover / NADPH consumption) with a known iNOS inhibitor as positive control, NOS1/NOS3 selectivity counterscreens, GR-independent conditions (GR antagonist or GR-deficient system), and ideally a human NOS2–beclomethasone/BDP co-structure with ligand density. A structure of the GXR–GPR97 complex, a GR-binding AC50, a docking score, a co-nomination, or a fall in NOS2 mRNA after steroid treatment cannot substitute.

---

## Overall conclusion and uncertainties

- The **disease–target** link is real but stays at association/prediction with independent convergence: reproducible NOS2 elevation in asthma airway epithelium, Th2 coupling, transcriptome-wide significance in one cohort, modest single-gene AUC, and placebo-controlled ICS suppression of NOS2 mRNA. Against it: smokers also show elevation, severity separation is not significant, one substudy does not replicate, FDR differs by cohort, genetics provide no instrument, and nothing demonstrates a functional role.
- The **target–drug** link is the breaking point: beclomethasone/BDP engage GR (and beclomethasone has a measured GPR97 complex), and corticosteroid treatment can indirectly lower NOS2 expression, but no human NOS2 binding/activity measurement or structure exists, the closest enzyme assay is a weak negative, and docking is only a prediction. The proposed full chain is therefore **not supported**.
- **Uncertainties:** array probes measure mRNA, not NOS2 protein, dimerization, or NO flux; cohort metadata lack medication adherence and FeNO for most subjects; GSE43696 and GSE4302 use different platforms and substudy/batch structures; LINCS CD signatures come from non-airway cell lines; PubChem assay coverage is incomplete and the mouse iNOS assay lacked numeric dose-response and deposited positive controls; GTEx v8 eQTLs are from bulk lung, not asthmatic airway epithelium; GWAS Catalog gene-to-association mapping is annotation-dependent. None of these limitations turns correlation into cause or expression change into direct engagement.

**Reproducibility:** `/app/analysis/analyze_GSE43696.py`, `analyze_GSE4302.py`, `check_GSE4302_controls.py`, `analyze_lincs.py`, `signature_convergence.py`, `analyze_pubchem_assays.py`, `gwas_nos2_region.py`, `nos2_variant_mr.py`, `gtex_nos2_eqtl.py`, `chem_similarity.py`, `dock_vina.py`, `analyze_7D76.py`, with corresponding `*_output.txt`, `*.json` and `*.csv` intermediates in the same directory.

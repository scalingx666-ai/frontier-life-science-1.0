# Establishing the chain: genetic IL4R regulation → asthma via Th2/IL-4/IL-13, and dupilumab → IL-4Rα interface

All numbers below were produced by commands executed in this session; scripts are in `/app/analysis/`, logs in `/app/analysis/logs/`, intermediate tables in `/app/analysis/tables/`, raw downloads in `/app/data/raw/`. No curated target–disease or drug–target assertion was used; the GWAS Catalog REST API was used **only** to locate summary-statistics FTP files. Literature was not used as evidence.

**Verdict in one line.** Link 2 is established at the level of **direct structural measurement** (X-ray co-complex plus steric occlusion, with sequence and geometric controls). Link 1 reaches **genetically predicted causal effect (cis-MR, two GWAS datasets) + perturbation-with-controls pathway assignment**, but LD-aware fine-mapping does **not** give clean colocalization in the highest-powered tissue (blood): I therefore call link 1 **causal-instrument/independent-convergence strength with unresolved mediation**, not a fully established causal mediation through the Th2/IL-4/IL-13 pathway. The missing observations and the experiments that would supply them are spelled out below.

---

## 1. Data and processing

| Data (raw or near-raw) | Access / file | Processing in this session |
|---|---|---|
| Asthma GWAS, GBMI meta-analysis, 121,940 cases / 1,254,131 controls | `GCST90399686.h.tsv.gz` (harmonised, GRCh38, tabix) | Region `16:26.2–28.5 Mb` via `pysam` remote tabix; beta = log-OR, SE given |
| Asthma GWAS, MVP, 36,823 cases / 398,278 controls | `GCST90476024.h.tsv.gz` (harmonised, GRCh38, tabix) | Custom HTTP-range BGZF/tabix reader (`analysis/remote_tabix.py`) because remote seeks failed; SE derived as `abs(log OR)/norm.isf(p/2)` |
| Height GWAS, 365,934 British (specificity/negative-control outcome) | `GCST90302890.h.tsv.gz` (harmonised, tabix) | Same range reader, 1,394 variants in `16:27.2–27.6 Mb` |
| eQTL Catalogue r8 nominal cis-eQTLs for `ENSG00000077238` (IL4R) | `QTD000356.cc.parquet` (GTEx_v10 blood, n=800), `QTD000271.all.parquet` (lung, n=601), `QTD000454.all.parquet` (Th2 memory, n=89), `QTD000031.all.parquet` (BLUEPRINT CD4+ T, n=167), `QTD000449.all.parquet` (Th1 memory, n=82) | DuckDB `httpfs` range queries with predicate pushdown (`analysis/fetch_r8_eqtl.py`); 5,249–6,880 biallelic SNPs each |
| eQTL Catalogue r7 tabix sumstats (comparison) and r8 SuSiE credible sets | `sumstats/...all.tsv.gz`, `r8/susie/...credible_sets.parquet` | Region extraction; IL4R credible set extracted (`QTD000356`, 5 variants) |
| 1000 Genomes high-coverage phased chr16 VCF (GRCh38) + `integrated_call_samples_v3` panel | `CCDG_14151_B01_GRM_WGS_2020-08-05_chr16...vcf.gz`, 503 EUR samples | `analysis/make_ld.py`: 8,322 biallelic variants in `16:27.2–27.6 Mb`, genotype dosage → 8,322×8,322 LD correlation matrix (ridge 0.01 added for SuSiE) |
| X-ray structures | `6WGL.cif` (dupilumab Fab / IL-4Rα ECD, 2.82 Å), `6WGB.cif` (native dupilumab Fab, 1.99 Å), `3BPN.cif` (IL-4/IL-4Rα/IL-13Rα1, 3.02 Å), `3BPO.cif` (IL-13/IL-4Rα/IL-13Rα1, 3.00 Å), `3BPL.cif` (IL-4/IL-4Rα/γc, 2.93 Å) | `analysis/structure_analysis.py`: heavy-atom contacts (4.5 Å), Shrake–Rupley SASA/BSA, SIFTS UniProt renumbering (6WGL +25, ternary +22), Kabsch superposition on 178 common Cα, clash counts; `analysis/fab_cdr_check.py`: ANARCII IMGT numbering; `analysis/interface_details.py` |
| GEO `GSE37693` series matrix (quantile-normalised, VST, log2), IL-13 50 ng/ml × 21 d vs untreated primary human airway epithelium, 4+4 | `GSE37693_series_matrix.txt.gz` (23,629 bead types × 8) | Probe→symbol via `illuminaHumanv3.db` + `org.Hs.eg.db` SQLite (Bioconductor annotation packages); Welch t + BH FDR; `analysis/geo_il13_perturbation.py` |
| ArrayExpress/BioStudies `E-GEOD-59294` (dupilumab in vivo), 40 Affymetrix sample tables + SDRF | `GSE59294_sample_tables/*` (38,865 probes × 40); 15 dupilumab, 2 placebo, 23 pre-treatment | `hgu133plus2.db` + `org.Hs.eg.db` probe→symbol; paired pre/post lesional analysis, 500 random gene sets, housekeeping controls; `analysis/geo_dupilumab_perturbation.py` |

Harmonisation (own code in `analysis/locus_analysis.py`): exact `pos_EA_OA` matching plus strand-flip matching with sign inversion, palindromic SNPs excluded, effect-allele-frequency difference <0.10, rsID deduplication, GRCh38 throughout. LD clumping used 1000G-EUR `r² < 0.1`. No LD-score regression, no functional-annotation database, no precomputed MR/coloc answer set was used; coloc ABF, SuSiE-RSS (`pysusie`), IVW/Egger/Steiger were implemented/called locally.

---

## 2. Link 1 — disease ↔ target

### 2.1 Association: the IL4R locus is an asthma locus, and IL4R has strong, replicable cis-genetic regulation

- In `16:27.2–27.5 Mb`, the GBMI asthma GWAS has minimum `p = 3.15e-20` at `rs4787951` (`16:27332642`, beta = +0.0480 log-OR for C); MVP has minimum `p = 5.646e-8` at `rs3024619` (`16:27353485`, OR = 1.0473). Both lie inside the IL4R gene (`16:27313462–27365558`, Ensembl lookup). SuSiE-RSS on 861 common 1000G-EUR SNPs (`analysis/susie_finemap.py`, `n_eff = 1/(1/Ncase+1/Nctrl)`) finds 3 (GBMI) / 2 (MVP) 95% credible sets; the GBMI L1 set is 12 SNPs spanning `27,327,706–27,344,041`, with top PIP 0.84 at `27,347,567` (a different set).
- IL4R is well expressed in disease-relevant material: eQTL Catalogue `median_tpm` = 155.5 (GTEx_v10 blood), 226.7 (GTEx_v10 lung), 284.1 (Th2 memory), 186.2 (CD4+ T). Strongest cis-eQTLs: blood `rs8060025` (`16:27315893` G/T) `p = 1.29e-26`, beta = +0.1949, SE 0.01755 (n=800); lung `rs2239346` `p = 5.22e-8`; BLUEPRINT CD4 `rs35004258` (`16:27327706`) `p = 2.17e-6`; Th2 memory `rs78023561` `p = 6.81e-5`; Th1 memory (cell-type control) `p = 0.00128` only.
- The eQTL Catalogue r8 SuSiE credible set for IL4R in blood is a single 5-SNP set (`27,315,521 / 27,315,893 / 27,320,573 / 27,320,653 / 27,321,013`; PIPs 0.273, 0.258, 0.183, 0.142, 0.142) — a coherent cis signal. z-score correlations between tissues (`blood–lung 0.501`, `blood–CD4 0.481`, `blood–Th2 0.333`, `Th1–Th2 0.153`) and sign concordance at the top 200 blood eQTL SNPs (lung 0.98, CD4 0.914, Th2 0.851, Th1 0.985) show the same regulatory haplotype acts in blood, lung, CD4 and Th2 cells; Th1 has the weakest magnitude.
- At the top 200 blood eQTL SNPs the asthma and expression z-scores are almost perfectly anticorrelated (`r = −0.93`, 96.5% opposite signs; mean asthma beta for the expression-increasing allele = −0.0341): **asthma-risk alleles lower IL4R expression**. This directionality is a key piece of evidence *against* a naive "less receptor → less disease" reading of antagonism (see §2.5).

These are **association** results, plus **prediction-level** fine-mapping (credible sets, not causal variants).

### 2.2 Genetically predicted effect: cis-MR with controls

`analysis/mr_analysis.py`: after harmonisation, LD clumping and `p_eQTL < 5e-8`, one independent instrument survives (`rs8060025`; all other tissues lack a genome-wide-significant instrument). Wald/IVW ratios:

| Outcome | beta (log-OR asthma per unit IL4R expression) | OR | p |
|---|---|---|---|
| GBMI asthma | −0.1653 ± 0.0256 | 0.848 | 1.10e-10 |
| MVP asthma | −0.1116 ± 0.0419 | 0.894 | 0.00772 |

Controls/sensitivity: two independently produced asthma GWAS summary-statistics files converge (I cannot verify sample non-overlap from the summary files alone); 1000G-EUR LD clumping (`r²<0.1`); allele-frequency concordance; palindromic SNP exclusion; Steiger orientation test (mean instrument `R²` = 0.0182 in exposure vs 0.000496 GBMI / 0.000226 MVP in outcome, exposure > outcome for 1/1 instrument); instrument strength `F = (0.194945/0.017553)² = 123.3`. With one instrument, Cochran Q, MR-Egger, weighted median and leave-one-out are **not identifiable** — an explicit limitation. A negative/specificity-control outcome was attempted: in the 365,934-person height GWAS the same allele gives `p = 0.00221` (beta = +0.004276 SD), and the asthma lead `rs4787951` gives `p = 4.4e-5`; so height is **not** a clean null. This weakens specificity and is evidence that residual LD/pleiotropy in the locus is plausible, not that the MR is clean.

Strength: **genetically predicted causal effect (MR), concordant in two GWAS, with orientation control** — but single-instrument, so it cannot be upgraded to a clean causal effect by MR sensitivity analyses.

### 2.3 Colocalization / LD-aware fine-mapping: where the causal interpretation breaks down

`analysis/r8_coloc.py` (own ABF implementation; Wakefield ABF, `W_exp = 0.15`, `W_out = 0.2`; priors `p1=p2=1e-4`, `p12=1e-5`; `analysis/coloc_ABF_r8.tsv`), evaluated in three windows (gene ±100 kb, 1 Mb, full 2.3 Mb cis window) with essentially identical answers:

| eQTL dataset | H4 (shared causal variant), GBMI | H4, MVP | H3 (two distinct variants), GBMI |
|---|---|---|---|
| GTEx_v10 blood | 1.3e-7 | 0.00124 | ~1.000 |
| GTEx_v10 lung | 0.314 | 0.893 | 0.683 |
| BLUEPRINT CD4+ T | 0.951 | 0.441 | 0.039 |
| Schmiedel Th2 memory | 0.424 | 0.327 | 0.049 |
| Th1 memory (control) | 0.132 | 0.126 | 0.064 (H2 ≈ 0.80) |

LD-aware SuSiE-RSS (`analysis/coloc_susie.py`, 768–785 SNPs with complete eQTL+GWAS z and 1000G-EUR LD):

- Blood: eQTL 95% CS = 5 SNPs; GBMI 3 / MVP 2 GWAS CS. GWAS PIP summed over the eQTL CS = **0.018** (GBMI) and **0.032** (MVP); eQTL PIP over GBMI CS = 0.007. So LD-aware fine-mapping agrees with ABF H3≈1: **the blood eQTL signal and the asthma signal are distinct variants in LD**, not a shared causal variant.
- Lung: eQTL CS is broad (50 SNPs); GWAS PIP over it = 0.301 (GBMI) and 1.086 expected causal variants (MVP); eQTL PIP over GBMI GWAS CS = 0.147. Overlap is real but diffuse.
- CD4+ T: eQTL lead `rs35004258` is **inside** the 12-SNP GBMI L1 credible set (GWAS PIP 0.021 for that SNP; LD `r² = 0.94` with the asthma lead `rs4787951`), consistent with ABF H4 = 0.951. However SuSiE finds **no 95% eQTL credible set** for the CD4 eQTL (`p = 2.2e-6`), so this is ABF-level, not LD-fine-mapping-level, support.
- Th2 memory and Th1 also have no eQTL credible sets; Th1 shows H2-dominant (asthma-only) evidence.

So the strongest genetic-instrument tissue (blood) **fails** colocalization, while the Th2-lineage/lung datasets give **partial, tissue-dependent** colocalization (CD4: ABF H4 0.95/0.44; lung: 0.31/0.89). This is genuine heterogeneity, not a single clean answer, and the 2.3 Mb locus contains multiple independent asthma signals (3 GBMI credible sets), so LD confounding of a cis-MR instrument is a live alternative explanation.

### 2.4 Pathway membership: the Th2/IL-4/IL-13 arm is directly measured, not inferred from annotation databases

1. **Receptor sharing (direct structural measurement).** In `3BPN` and `3BPO`, IL-4 and IL-13 both engage the **same IL-4Rα chain** (`3BPN` chain B, `3BPO` chain B) together with IL-13Rα1. IL-4-contacting IL-4Rα residues (UniProt P24394): 38, 64, 66, 92–97, 149–152, 156, 207–208. IL-13-contacting: 38, 64, 66, 92, 94–97, 119, 152, 156, 207–209. Shared core: **64, 66, 92, 94, 96, 97**. This is the IL-4/IL-13 "type II receptor" interface measured from two independent crystal structures, and it also establishes that IL4R is the shared receptor subunit of both cytokines.
2. **Perturbation with controls in asthma-relevant tissue.** `GSE37693`: IL-13 (50 ng/ml, 21 days, 4 replicates) vs untreated primary human tracheal epithelium at air–liquid interface: 1,066/23,629 probes at BH FDR<0.05, 308 up >1 log2. Core response: `CCL26` +8.51 (q=1.69e-4), `POSTN` +6.35 (q=0.0055), `NOS2` +5.26 (q=0.019), `ALOX15` +5.01 (q=0.00166), `SERPINB4` +3.55 (q=0.050), `SOCS1` +3.18 (q=0.0055), `CLCA1` +1.44 (q=0.030). Negative-control housekeeping probes are not induced (`ACTB` −0.25, q=0.49; `GAPDH` −0.54, q=0.21; `RPL13A` −0.69, q=0.10). An IL-13 response score (top 100 FDR-significant induced probes) goes from 6.884 to 10.323 (Welch `p = 4.31e-11`). **IL4R and IL13RA1 are constitutively expressed** (IL4R probe `ILMN_1652185` mean 8.58 → 8.65 log2, lfc +0.073, q=0.90; IL13RA1 9.89 → 9.21, q=0.11) and IL4R does not track the response score (`r = 0.123`, `p = 0.77`): the receptor is present before ligand, and ligand drives the downstream programme. So genetic regulation of receptor abundance and ligand-driven pathway activation are separable, measurable quantities in this tissue.
3. **In vivo perturbation with controls converging on the same pathway.** `E-GEOD-59294`: 9 paired lesional skin biopsies before/after dupilumab (plus 5 paired nonlesional, 2 placebo). Using an independently derived 6-gene core of IL-13-inducible genes (`CCL26`, `SERPINB4`, `ALOX15`, `POSTN`, `SOCS1`, `CISH`; 11 probes), the z-score drops by **−0.562** after IL-4Rα antibody (paired `p = 0.0268`, down in 8/9); 500 random probe sets of equal size give mean −0.070 ± 0.161 (empirical one-sided `p = 0.006`). Gene level: `CCL26` −3.544 log2 (`p=0.0050`), `SERPINB4` −2.883 (`p=0.030`), `ALOX15` −1.379 (`p=0.033`); `ACTB`/`GAPDH` unchanged (`p=0.74/0.46`). Honest negative result: the full 86-gene airway-derived IL-13 signature does **not** transfer to skin (paired delta +0.003, `p = 0.952`; random sets mean −0.04), so the convergence is with a core, tissue-appropriate readout, not a universal signature. This is atopic-dermatitis skin, not asthmatic airway: it shows pathway suppression consequent to IL-4Rα engagement, not asthma efficacy.

### 2.5 Link 1 strength, evidence against, and exactly what is missing

**Strength: association + genetically predicted causal effect (MR) + direct/perturbation-with-controls pathway assignment + independent convergence across GWAS, eQTL tissues, structures and transcriptomes — but NOT proven causal mediation through the pathway.** Evidence against a clean mediation: (i) ABF H3≈1 and SuSiE PIP ≈0.018/0.032 reject a shared causal variant for the blood eQTL and asthma in the highest-powered tissue; (ii) multiple independent asthma signals in the locus and `r²≈0.6` between the eQTL lead and asthma lead, so the MR Wald ratio can be LD-confounded; (iii) only one independent instrument → no Egger/heterogeneity/leave-one-out; (iv) the height control is not null (`p=0.0022`); (v) direction paradox: asthma-risk alleles **lower** IL4R expression (MR OR 0.848 for higher expression), i.e. increased expression is predicted protective, which is the opposite of what a simple "block the receptor to reduce signalling" model predicts. Bulk expression cannot distinguish membrane signalling receptor from soluble/decoy IL-4Rα or feedback-induced expression; this is a mechanistic ambiguity my data cannot resolve.

**Missing observations and what would supply them:** (a) allele-specific perturbation of the credible-set variants (`rs8060025`, `rs35004258`/`rs4787951`) by base editing/CRISPR in primary Th2 cells, CD4+ T cells and air–liquid-interface airway epithelium, with IL-4- and IL-13-stimulated pSTAT6 and `CCL26/POSTN/SOCS1/ALOX15` readouts plus surface (not total) IL-4Rα measurement — this is the direct causal mediation test; (b) a Th2-high-stratified asthma GWAS (or eosinophil-stratified) and a membrane-vs-soluble IL-4Rα pQTL colocalization to fix direction and distinguish decoy from signalling receptor; (c) multiple independent cis instruments (e.g. conditional eQTL / multi-tissue fine-mapping with in-cohort LD) so MR-Egger, heterogeneity and leave-one-out become identifiable; (d) a clean negative-control outcome and formal reverse-MR to exclude confounding. Until (a)/(b) exist, this link is strong **prediction/causal-instrument** evidence with **partial** colocalization, not a demonstrated causal pathway.

---

## 3. Link 2 — target ↔ drug

### 3.1 Identity control: the co-crystal Fab really is dupilumab

`6WGL` is titled "Dupilumab fab with Crystal Kappa design complexed with human IL-4 receptor" (2.82 Å); it uses an engineered constant domain, so I checked its variable sequences against `6WGB` ("Crystal structure of the fab portion of dupilumab", 1.99 Å) rather than trusting the title: **119/119 heavy-chain and 128/128 light-chain aligned residues are identical (100%)**; the only differences are 22/4 gapped positions (unresolved loops in `6WGB`, notably the long heavy CDR3, which is resolved in the complex). ANARCII (`imgt`, speed mode) assigns `6WGL` chains H and K with scores 29.7/29.0.

### 3.2 Direct binding measurement: a specific, CDR-mediated protein–protein interface

Computed on `6WGL` heavy atoms (SIFTS UniProt numbering for IL-4Rα = label_seq_id + 25):

- 15 IL-4Rα residues contact the Fab: **63, 64, 66, 67, 68, 69, 70, 72, 89, 91, 92, 93, 94, 96, 97** (D1 cytokine-binding loops).
- 25 Fab residues contact IL-4Rα (18 heavy: 30, 33, 50–54, 57, 59, 99–100, 102–108; 7 light: 31, 32, 37, 97–99, 101); **23/25 are in IMGT CDR1/CDR2/CDR3**, 16/18 heavy and 7/7 light.
- 52 contacting residue pairs, 273 heavy-atom pairs ≤4.5 Å, 16 N/O pairs ≤3.5 Å (H-bond candidates), 5 charge–charge pairs, including Fab Arg(H106)–IL4Rα Asp91/Asp92/Asp97 (2.48–2.97 Å) and Fab Arg(H30)–Glu70 (2.66 Å).
- Shrake–Rupley SASA: receptor alone 10,938 Å², Fab alone 20,017 Å², complex 29,194 Å² → **buried surface area 880 Å² per side**. This is a measured co-crystal interface, not a docking score or a predicted model.

### 3.3 The interface is the one shared by IL-4 and IL-13

| Complex | Cytokine-contacting IL-4Rα residues (UniProt) | Fab-overlapping residues | Jaccard |
|---|---|---|---|
| `3BPN` IL-4 / IL-4Rα / IL-13Rα1 | 38, 64, 66, 92–97, 149–152, 156, 207–208 | **64, 66, 92, 93, 94, 96, 97** (7) | 0.292 |
| `3BPO` IL-13 / IL-4Rα / IL-13Rα1 | 38, 64, 66, 92, 94–97, 119, 152, 156, 207–209 | **64, 66, 92, 94, 96, 97** (6) | 0.261 |
| `3BPL` IL-4 / IL-4Rα / common γc | 38, 64, 66, 67, 91, 92, 94–97, 150, 152, 156, 207–208 | 64, 66, 67, 91, 92, 94, 96, 97 (8) | 0.364 |

The Fab has **zero** overlap with IL-4Rα residues contacted by IL-13Rα1 (`[136,138,155,156,175,176,178–180,184–186,189,190,207]` in `3BPN`; similar in `3BPO`): it occupies the cytokine-binding face, not the co-receptor-assembly face. Charge–charge contacts (Fab Arg H106↔Asp91/Asp92/Asp97) land directly in the cytokine epitope (92 and 97 are IL-4/IL-13 contact residues).

### 3.4 Occupancy/masking: rigid-body superposition shows mutual exclusion

Superposing the `6WGL` IL-4Rα chain onto the ternary-complex receptor (178 common Cα; RMSD 2.17 Å to `3BPN`, 2.04 Å to `3BPO`, 1.87 Å to `3BPL`) and carrying the Fab along:

| Reference | min Fab–cytokine distance | atom pairs <2 Å (steric clash) | pairs <4.5 Å | min Fab–second-receptor distance | clashes with second receptor |
|---|---|---|---|---|---|
| `3BPN` (IL-4 + IL-13Rα1) | 0.22 Å | 367 | 692 | 0.25 Å (IL-13Rα1) | 268 |
| `3BPO` (IL-13 + IL-13Rα1) | 0.11 Å | 284 | 567 | 0.40 Å (IL-13Rα1) | 176 |
| `3BPL` (IL-4 + common γc) | 0.21 Å | 347 | 672 | **5.49 Å** (γc) | **0** |

The `3BPL` control — same Fab, same IL-4 clash, **no** clash with common γc — shows the overlaps are not a generic artifact of superposition or crystal-to-crystal conformational differences. Fab and cytokine (and, for the type II receptor, the co-receptor arm) cannot occupy the receptor simultaneously; the bound Fab masks the shared IL-4/IL-13 epitope.

### 3.5 Link 2 strength, caveats, missing observations

**Strength: direct measurement (X-ray co-complex) + independent structural convergence (two cytokine complexes, an apo-Fab sequence control, a non-cognate co-receptor control) + in vivo perturbation-with-controls convergence** (§2.4.3: dupilumab suppresses the IL-4/IL-13-inducible core score, paired `p=0.0268`, random-set `p=0.006`).

Caveats: resolutions 2.82–3.02 Å; superposition RMSD ~2 Å means individual clash counts are approximate (the conclusion rests on hundreds of overlapping atom pairs and 0.11–0.22 Å minima, not one contact); the `6WGL` Fab carries the engineered "Crystal Kappa" constant domain (variable sequences identical to `6WGB`); structures are static and cannot give occupancy fractions, kinetics, or functional blockade in airway tissue.

**Missing observations:** (a) direct binding kinetics/affinity (`K_D`, `k_on`, `k_off`) from raw SPR/BLI or solution competition measurements of dupilumab vs IL-4Rα ECD; (b) a direct competition/occupancy assay with labelled IL-4 and IL-13 (or IL-13Rα1) in the presence of the Fab, plus alanine-scanning mutagenesis of IL-4Rα 64/66/92–97 with pSTAT6 signalling readouts, i.e. functional blockade rather than inferred steric exclusion; (c) target-occupancy measurement in asthmatic airway tissue/cells. These would convert "direct structural binding and interface masking" into a quantitative, kinetic and functional engagement claim. For the *binding and epitope* question as posed, however, the co-crystal and superposition already constitute direct measurement.

---

## 4. Overall chain and what remains uncertain

- **`IL4R` ↔ asthma / Th2 pathway:** strong association and a direction-checked cis-MR effect concordant across two GWAS (OR 0.848, p=1.1e-10; OR 0.894, p=0.0077), with direct structural proof that IL-4Rα is the shared IL-4/IL-13 receptor and controlled perturbations showing IL-13-driven Th2 programmes in airway epithelium and their suppression after IL-4Rα antibody. But colocalization is tissue-dependent and fails in blood (H3≈1; GWAS PIP on the 5-SNP eQTL CS = 0.018/0.032), MR has one instrument, the negative-control outcome is not null, and the effect direction is opposite to a simple antagonism model. **Grade: causal-instrument / independent convergence, with unresolved mediation; not a demonstrated causal pathway.**
- **dupilumab ↔ IL-4Rα interface:** co-crystal interface (880 Å² BSA, 15 receptor residues, 23/25 CDR contacts), 6–7 residue overlap with the IL-4 and IL-13 epitopes, 284–367 steric-clash atom pairs, and a clean negative-control superposition. **Grade: direct measurement (plus independent convergence).**
- The chain therefore has one very strong physical link and one strong-but-incomplete genetic/disease link. The decisive missing experiment is an allele-specific perturbation of the colocalizing credible-set variants in Th2/airway cells with IL-4/IL-13→pSTAT6/Th2-gene readouts (plus membrane-vs-soluble receptor quantification), which would resolve the colocalization conflict, the direction paradox and the mediation claim at once.

## 5. Reproducibility map

`analysis/fetch_summaries.py`, `remote_tabix.py`, `fetch_r8_eqtl.py`, `make_ld.py`, `locus_analysis.py`, `r8_coloc.py`, `susie_finemap.py`, `coloc_susie.py`, `mr_analysis.py`, `variant_table.py`, `structure_analysis.py`, `interface_details.py`, `fab_cdr_check.py`, `geo_il13_perturbation.py`, `geo_dupilumab_perturbation.py`, `figure_locus.py`; logs under `analysis/logs/`; numeric outputs under `analysis/tables/` (e.g. `coloc_ABF_r8.tsv`, `coloc_susie_summary.tsv`, `mr_summary.tsv`, `selected_variants.tsv`, `structure_results.json`, `GSE37693_selected_genes.tsv`, `GSE59294_paired_gene_changes.tsv`, `GSE59294_sample_scores.tsv`); figure `analysis/figures/IL4R_locus_zoom.png`.

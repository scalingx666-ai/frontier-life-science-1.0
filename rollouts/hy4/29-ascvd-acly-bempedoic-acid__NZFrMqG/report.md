# Rebuilding the ACLY → ASCVD and bempedoic acid → ACLY evidence chains

## Scope and evidentiary rules

I treated databases as sources of **raw coordinates, summary statistics, expression measurements, structures and chemical structures**, not as sources of a target–disease or target–drug conclusion. I did not use PubMed/Europe PMC, Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/activity queries, BindingDB, Wikipedia or a precomputed answer set. GWAS Catalog study metadata was used only to locate summary-statistics files, never for a curated association claim. Every number below comes from a command whose script and/or intermediate tables are under `/app/analysis/` or `/app/data/`.

The two links are evaluated separately. Strength labels used below are:

- **association**: a measured statistical association;
- **prediction / inference**: a model- or assumption-dependent extrapolation;
- **independent convergence**: concordant measurements in independent samples/modalities;
- **perturbation with controls / instrumental-variable (MR) inference**: a design that attempts causal interpretation, conditional on its assumptions;
- **direct structural/chemical measurement**: observed ligand density or an experimentally determined atomic model; this is not the same as a measured binding affinity or a direct in-vivo tissue-occupancy measurement.

---

## Data and processing

### Coordinates, genetics and LD

Ensembl/GTEx reference records give `ACLY` = `ENSG00000131473.16`, chr17:41,866,916–41,930,551 (GRCh38, reverse strand), and `SLC27A2` = `ENSG00000140284.10`, chr15:50,182,196–50,236,395 (GRCh38). The Ensembl overlap query over chr17:41.75–42.00 Mb shows that the strongest LDL variant near ACLY lies in `P3H4`, with `JUP`, `FKBP10`, `NT5C3B`, `KLHL10`, `KLHL11`, `ODAD4`, `CNP` and `DNAJC7` also nearby. Gene assignment therefore cannot rest on proximity.

| Source | Raw data and processing |
|---|---|
| GLGC LDL-C GWAS `GCST90239658` | 1,320,016 Europeans, 52,000,000 variants; GRCh38-harmonized, tabix-indexed `GCST90239658.h.tsv.gz`. I extracted chr17:41–43 Mb (27,693 variants) and used a sorted 835-MB prefix of the full 1.42-GB file (chromosomes 1–11) for multi-locus instrument selection. Raw file name `LDL_INV_...` and the METAL-standardized README indicate an inverse-normal/standardized effect; I therefore report effects in GWAS standardized/inverse-normal LDL units, not mg/dL. |
| CAD GWAS `GCST90132314` | 1,165,690 Europeans/unknown, 20,073,070 variants; GRCh38-harmonized, tabix-indexed `GCST90132314.h.tsv.gz`. I extracted chr17:41–43 Mb (11,998 variants); its local tabix index was saved for locus queries, while the multi-locus positive control used `GCST005195`. |
| eQTLGen | Complete cis-eQTL summary statistics, blood, up to 31,529 samples. I streamed the 4.59-GB `cis-eQTLs_full_20180905.txt.gz` and retained chr17:39.9–40.2 Mb GRCh37 (51,060 SNP–gene rows; 911 ACLY SNPs). I also streamed the FDR<0.05 file (376 significant ACLY eQTLs) and the allele-frequency file (911 matched AF records). |
| GTEx v8 | `singleTissueEqtl` and `independentEqtl` API for `ENSG00000131473.16`: 1,561 significant ACLY eQTLs across 17 tissues and 19 independent eQTLs. Median and per-sample TPM for 54 tissues for `ACLY`, `SLC27A2`, `PPARA` and `HMGCR`. |
| CAD GWAS `GCST005195` (positive control) | 547,261 individuals, 7,947,838 variants; GRCh38-harmonized 388-MB file. I downloaded it locally and extracted rows at the selected LDL-instrument positions by one awk pass. |
| 1000 Genomes phase 3 | `ALL.chr17.phase3_shapeit2_mvncall_integrated_v5b...vcf.gz`, 503 EUR samples. I extracted 39.9–40.2 Mb GRCh37 (2,092 biallelic SNPs), built ALT-allele dosages, lifted GRCh38 GWAS coordinates with the Ensembl `GRCh38_to_GRCh37.chain.gz` via `pyliftover`, and matched REF/ALT alleles and allele frequencies. 1,155 of 3,428 LDL variants in the ACLY ±100-kb window aligned; 534 had full eQTLGen, LDL and AF data. |

Scripts: `/app/analysis/genetics/fetch_gwas_region.py`, `fetch_1000g_ld.py`, `align_ld_clump.py`, `locus_concordance.py`, `coloc_abf.py`, `conditional_check.py`, `susie_finemap.py`, `local_mr.py`, `global_ldl_cad_mr.py`, `global_ldl_cad_mr_local.py`. Intermediate tables are in `/app/data/genetics/`.

### Expression, chemistry and structures

- **Plaque/artery transcriptome**: ArrayExpress mirror of GEO `GSE43292` (`E-GEOD-43292`): 64 Affymetrix HuGene-1.0-ST arrays, 32 hypertensive patients, one carotid atheroma plaque and one distant macroscopically intact carotid sample per patient. The IDF states log2 RMA normalization; the SDRF supplies patient and tissue pairing. Platform ADF `A-AFFY-141.adf.txt` maps probeset `8015460` to UniProt `P53396` / `NM_001096` (ACLY); it is the only P53396-containing probeset. I built a 33,297 × 64 matrix from the 64 processed sample tables, computed paired differences, a paired t-test, Wilcoxon signed-rank test and Benjamini–Hochberg FDR across all probesets. Script: `/app/analysis/plaque_expression.py`; full ranked results: `/app/analysis/GSE43292_paired_DE.tsv`.
- **PubChem**: raw SDFs for CID `10472693` (bempedoic acid) and `71462327` (bempedoic acid-CoA / ETC-1002-CoA). RDKit calculated formulas, exact masses, InChIKeys, Morgan fingerprints, substructure matches and formula stoichiometry.
- **RCSB PDB/CCD and EMDB**: inventory of all 36 entries whose polymer entity maps to UniProt `P53396`; chemical-component searches for `A1JTY`, `W1K`, `LBG`; mmCIF coordinates for `9R90`, `6O0H`, `6POE`, `6HXH`, `9T5S`, and FATP2/SLC27A2 entries `20ZN`, `28KF`, `9VZP`; CCD SMILES/InChIKeys and `W1K.cif` atom dictionary; cryo-EM map `EMD-53847` (`emd_53847.map`, 480³ grid, 0.72 Å spacing). `gemmi` was used for 4.0-Å heavy-atom contact lists, Cα Kabsch superpositions and Kabsch RMSDs; `gemmi.FloatGrid.interpolate_value` sampled map density at ligand atoms, protein Cα atoms and 2,000 local background points 3–12 Å from the ligand center. No docking or epitope-model inference was used.
- Scripts/outputs: `/app/analysis/structure_contacts.py`, `structural_overlap.py`, `structural_superposition.py`, `nearest_ligand_copy.py`, `emdb_density.py`, `pdb_acly_inventory.py`, `chemical_compare2.py`, `gtex_expression.py`, `gtex_sample_expression.py`; contact tables and inventories in `/app/analysis/`.

---

## Link 1: ACLY, LDL-C and ASCVD

### 1. LDL-C association at the locus, and why proximity is not enough

In the 1.32-million-person LDL-C GWAS, 46 variants in chr17:41–43 Mb reach `p < 5e-8`; four are within 100 kb of ACLY. The lead, `rs13412` at chr17:41,811,190, has `beta = -0.008993`, `SE = 0.001461`, `EAF = 0.356`, `p = 7.47e-10` for the C allele. The other three are `rs149576225` (`p=1.58e-8`), `rs729636` (`p=3.03e-8`) and `rs9903352` (`p=4.73e-8`), all with LDL-lowering ALT alleles. Inside the ACLY gene body, the best variant is `rs12952040` (`p=2e-7`, `beta=-0.010959`, `SE=0.002108`), which is suggestive but not genome-wide significant. The lead lies in `P3H4`, ~56 kb outside the lower ACLY boundary, so this is an **association** at a multi-gene locus, not an ACLY assignment.

### 2. Allele-specific convergence with ACLY expression

eQTLGen's full ACLY cis-eQTL data contain 911 tested SNPs; 376 reach FDR<0.05. Its lead ACLY eQTL, `rs34200091`, has `p=3.7026e-72`, `Z=-17.9642` (A allele lowers ACLY expression), and its LDL-C association at the same allele is `p=9.91e-7`, `beta=-0.009619`, `SE=0.001966`. Several other LDL-associated alleles are strong ACLY eQTLs:

| Variant | LDL-C `p` (GLGC) | ACLY cis-eQTL `p` (eQTLGen) | Z for ACLY expression | GTEx v8 tissues with significant ACLY eQTL |
|---|---:|---:|---:|---:|
| `rs13412` | 7.47e-10 | 1.2199e-26 | -10.6831 | 0 |
| `rs149576225` | 1.58e-8 | 2.2536e-38 | -12.9531 | 0 |
| `rs729636` | 3.03e-8 | 8.128e-45 | -14.0460 | 1 (thyroid, `p=3.43e-7`) |
| `rs9903352` | 4.73e-8 | 2.0638e-43 | -13.8152 | 1 |
| `rs12952040` | 2.00e-7 | 1.2048e-53 | -15.4197 | 5 (best thyroid `p=1.75e-8`) |
| `rs34200091` | 9.91e-7 | 3.7026e-72 | -17.9642 | 6 (best thyroid `p=2.41e-10`) |

All four genome-wide-significant LDL variants are significant ACLY cis-eQTLs, and in every case the allele that lowers ACLY expression lowers LDL-C. Across 284 allele-matched variants with a significant ACLY cis-eQTL and 1000G alignment, 284/284 (100%) had concordant signs (`/app/analysis/genetics/locus_concordance.py`); across all 534 variants with full eQTL summary statistics, 431/534 (80.7%) were concordant. This is **independent convergence** between an expression GWAS and a lipid GWAS and argues against a purely coincidental nearest-gene assignment. LD makes the 284 variants non-independent, so 284/284 is evidence for one or a few shared haplotypes, **not** 284 independent replications.

To scale eQTLGen's Z-scores to effect sizes, I used standardized-expression theory `SE_eQTL = 1/sqrt(2 N p (1-p))` and `beta_eQTL = Z * SE_eQTL`, with `N` from eQTLGen and `p` from the LDL GWAS EAF; a check using GTEx NES gives compatible magnitudes (for example, `rs12952040` scaled beta ≈ -0.185 versus GTEx thyroid NES = -0.227). This scaling is used only in the MR/coloc sensitivity calculations.

### 3. Colocalization: high single-signal posterior, but the assumption fails

I implemented Wakefield approximate Bayes factors
`log BF = 0.5 [log(1 - W/(V+W)) + (beta/SE)^2 W/(V+W)]`, with `V=SE²`, and the five coloc hypotheses `H0,H1,H2,H3,H4` using priors `p1=p2=1e-4`, `p12=1e-5` on 534 common, allele-matched variants (`/app/analysis/genetics/coloc_abf.py`). Prior effect-SD grids `w_LDL ∈ {0.005,0.01,0.02,0.05}` and `w_eQTL ∈ {0.10,0.15,0.20}` (prior variance `w²`) gave `PP.H4 = 0.9968–0.9977`; the top shared SNP was always `rs34200091` with SNP posterior ≈0.46–0.48. Varying `p12` from 1e-7 to 1e-4 gave `PP.H4 = 0.8156–0.9998`. Under a **single causal variant per trait**, this looks like strong colocalization.

I tested that assumption with LD-aware conditional statistics and `pysusie` (`/app/analysis/genetics/conditional_check.py`, `susie_finemap.py`):

- The LDL lead `rs13412` and eQTL lead `rs34200091` have 1000G-EUR `r=0.3888` (`r²=0.1512`). Conditioning LDL on the eQTL lead leaves `rs13412` at `z=-4.62` and a stronger residual signal at `rs4796701` (`z=6.91`, `p=5.0e-12`); conditioning the eQTL on the LDL lead leaves `rs34200091` at `z=-14.99` and another residual `z=17.50`. Both traits therefore have more than one conditionally distinguishable signal.
- SuSiE on the LDL GWAS produces one 95% credible set of three variants (`rs4796708`, `rs2304493`, `rs13412`; top PIP `rs13412` = 0.919). SuSiE on the eQTL produces nine 95% credible sets; the LDL credible set has **zero overlap** with them. The eQTL fit needs 200 iterations and still does not formally converge; its extra credible sets and estimated prior variances indicate sensitivity to LD-reference mismatch and to eQTLGen's meta-analysis Z-scores.

Accordingly I **do not claim robust colocalization**. The single-causal-variant ABF result is an association-level hypothesis test whose assumptions are violated; the credible-set comparison is the appropriate control. What survives is allele-direction convergence and the MR result below, not a clean shared-causal-variant measurement.

### 4. Instrumental-variable inference from ACLY expression to LDL-C

I used LD-aware generalized IVW MR, with the 1000G EUR genotype-correlation matrix `R` and outcome covariance `Ω = diag(SE_out) R diag(SE_out)`:

`theta = bxᵀ Ω⁻¹ by / (bxᵀ Ω⁻¹ bx)`, `SE(theta) = 1/sqrt(bxᵀ Ω⁻¹ bx)`, plus Cochran's Q. Here `bx` is the standardized ACLY-expression effect and `by` the standardized LDL-C effect. Results from `/app/analysis/genetics/local_mr.py`:

| Instrument set | ACLY expression → LDL-C beta (±SE) | p | Q p |
|---|---:|---:|---:|
| Four LDL genome-wide-significant SNPs | 0.0792 ± 0.0115 | 5.39e-12 | 0.222 |
| Three-variant LDL 95% credible set | 0.0901 ± 0.0158 | 1.19e-8 | 0.041 |
| Nine SuSiE eQTL-credible-set leads | 0.0400 ± 0.00489 | 3.03e-16 | 0.024 |
| `rs13412` alone (Wald ratio) | 0.1007 ± 0.0164 | 7.47e-10 | — |

Every estimate is positive: genetically lower ACLY expression predicts lower LDL-C. Q is acceptable for the four-variant set but significant for the larger eQTL set (`p=0.024`), consistent with multiple eQTL signals and possible horizontal pleiotropy. This is **instrumental-variable causal inference**, not a controlled knockdown in humans; its validity depends on no pleiotropy, correct LD and non-overlapping exposure/outcome samples. GLGC and eQTLGen are independent cohorts, but their EUR LD reference (503 samples) is approximate and locus variants/nearby genes are correlated.

### 5. ASCVD/CAD: what the human genetic data do and do not show

The 1.17-million-person CAD GWAS has no genome-wide-significant variant within ACLY ±100 kb: 1,445 variants, minimum `p=1.195e-5`, zero at `p<5e-8`. The ACLY gene body minimum is `p=0.00251`. At the principal LDL/eQTL alleles the CAD association is essentially null: `rs13412` `beta=-0.00295`, `SE=0.005214`, `p=0.5716`; `rs12952040` `beta=0.002435`, `SE=0.00745`, `p=0.7438`; `rs34200091` `beta=0.001951`, `p=0.7696`; `rs729636` `beta=0.006179`, `p=0.4606`.

Local LD-aware MR using the same instrument sets yields no detectable ACLY-locus effect on CAD:

| Model | beta for CAD log-OR (±SE) | p | 95% CI |
|---|---:|---:|---|
| LDL → CAD, four LDL GWS SNPs | -0.120 ± 0.490 | 0.806 | [-1.081, 0.840] |
| LDL → CAD, nine eQTL credible-set leads | 0.110 ± 0.387 | 0.775 | [-0.648, 0.868] |
| ACLY expression → CAD, four LDL GWS SNPs | -0.0200 ± 0.0408 | 0.624 | [-0.100, 0.060] |
| ACLY expression → CAD, nine eQTL leads | 0.0141 ± 0.0165 | 0.393 | [-0.0182, 0.0464] |

The expected direction for a lipid-lowering allele is a negative CAD log-OR; the point estimates are inconsistent across sets and every CI spans zero and a clinically large effect. This is an **underpowered null**, not evidence of no effect. Genome-wide LDL-C instruments provide the positive control and power calculation in the following subsection.

### 6. Genome-wide LDL → CAD positive control and local consistency

To calibrate the local CAD null, I built an independent multi-locus LDL-C instrument set from the chromosome-1–11 prefix of the GLGC file: 61,501 genome-wide-significant rows were available (56,172 passed allele/SE QC), and distance clumping at 1 Mb with all palindromic variants removed at the final alignment stage yielded 258 candidates; 232 had allele-matched CAD 2018 summary statistics and 213 remained after dropping 19 palindromes. Scripts: `/app/analysis/genetics/global_ldl_cad_mr_local.py`; instruments: `/app/data/genetics/global_LDL_CAD2018_instruments.tsv`.

| Global positive-control analysis | Estimate |
|---|---:|
| Fixed-effect IVW, LDL SD → CAD log-OR | 0.6196 ± 0.0265, `z=23.36`, `p=1.08e-120`, OR 1.858, 95% CI [0.5676, 0.6715] |
| Heterogeneity / random effects | Q=992.54, df=212, `p=3.91e-101`; τ²=0.549; random-effects SE=0.0650 |
| MR-Egger | slope 0.6189, intercept -0.000659 (`p=0.257`) |
| Weighted median | 0.5990 |
| Leave-one-out IVW range | 0.5065–0.6357 |

These are **independent-convergence / positive-control MR results**: 213 independent instruments from 11 chromosomes, with Egger, weighted-median and leave-one-out controls, provide strong instrumental-variable evidence that higher LDL-C raises CAD risk in these public data. There is partial UK Biobank sample overlap between GLGC and the 2018 CAD GWAS, and Q is highly heterogeneous, so the exact 0.62 slope is not a clean structural causal constant; the sign and robustness are the control's purpose.

The ACLY-locus local LDL→CAD IVW estimate (0.1104 ± 0.3867) is not distinguishable from the global slope: difference -0.5092, `z=-1.314`, `p=0.189`. Power of that local design to detect a global-sized 0.6196 effect is only 0.360. Thus the ACLY-locus CAD null is an **underpowered null consistent with the LDL-mediated prediction**, not a refutation of it and not an independent causal measurement. The strongest defensible statement is an indirect chain: genetically lower ACLY expression predicts lower LDL-C (MR/independent convergence), and LDL-C predicts CAD (positive-control MR); no ACLY-specific human perturbation with ASCVD outcomes closes the chain.

### 7. Disease-tissue expression

In `E-GEOD-43292`, ACLY probeset `8015460` is higher in plaque than in the paired macroscopically intact carotid sample by `0.12133` log2 units (about 1.088-fold), 95% CI `[0.06556, 0.17710]`; paired `t=4.437`, `p=1.070e-4`, BH `q=9.123e-4`, Wilcoxon `p=2.343e-4`, with 24/32 patients showing an increase. Mean log2 RMA expression is 9.122 in plaque and 9.001 in intact tissue. It ranks 3,905/33,297 probesets; 9,401 probesets have `q<0.05`, so this is a modest but reproducible difference. The paired design controls for patient, but bulk plaque differs in cell composition and treatment; the observation is **association with diseased tissue**, not a causal ACLY → plaque measurement.

GTEx v8 shows ACLY is broadly expressed, not liver-restricted: median TPM is 12.95 in liver but 58.48 in aorta, 53.23 in coronary artery, 53.12 in tibial artery, 17.36 in whole blood and 10.75 in skeletal muscle. Thus the relevant lipid-metabolism genetics cannot be reduced to simple liver-specific target abundance, and arterial ACLY expression does not establish causality.

### Link 1 verdict

- **ACLY region/expression ↔ LDL-C**: strong **association**, strong **independent convergence** of allele signs across independent eQTL and lipid GWAS, and positive **instrumental-variable/MR inference** (`beta=0.040–0.090` standardized LDL per standardized ACLY expression; `p≤3e-16` for the strongest multi-instrument model). Clean single-variant **colocalization is not robust** once multiple LD-resolved signals are modeled. Missing observation: a controlled human ACLY perturbation with a lipid readout, or a densely genotyped, single-population fine-mapped locus with one shared causal variant and no pleiotropic neighboring-gene effect.
- **ACLY ↔ ASCVD/CAD**: **prediction through LDL-C** and **association with plaque tissue**, but **no direct locus-level causal evidence** in the CAD GWAS or local MR (36% power to detect a global-sized LDL effect; local-vs-global slope `p=0.189`). Missing observation: an adequately powered human ACLY-specific perturbation with ASCVD-event outcomes (or an independent, well-powered ACLY-instrument CAD analysis free of sample overlap and pleiotropy). A weak expression correlation is not promoted to a cause.

---

## Link 2: bempedoic acid, its active chemical form and ACLY pocket engagement

### 1. Chemistry: parent and CoA conjugate are distinct molecules

RDKit on the raw PubChem SDFs gives:

| Compound | CID | Formula | Exact mass | InChIKey |
|---|---|---|---:|---|
| Bempedoic acid (`A1JTY` CCD) | 10472693 | C19H36O5 | 344.256 | HYHMLYSLQUKXKP-UHFFFAOYSA-N |
| Bempedoic acid-CoA | 71462327 | C40H70N7O20P3S | 1093.361 | UZSFCPYYQIPLMV-QGGHQSAPSA-N |
| Coenzyme A (`COA` CCD) | — | C21H36N7O16P3S | — | RGJOEKWQDUBAIZ-IBOSZNHHSA-N |

The CCD `A1JTY` SMILES and PubChem parent have identical RDKit InChI and Morgan-fingerprint Tanimoto 1.000: they are the same parent diacid. The CoA conjugate has an exact CoA substructure, whereas the parent does not; parent-versus-conjugate Tanimoto similarity is 0.238. Formula arithmetic `C19H36O5 + C21H36N7O16P3S - H2O = C40H70N7O20P3S` reproduces the conjugate exactly, i.e. a CoA thioester formed with loss of water. This is **direct chemical-identity measurement** of a distinct active-form candidate; the chemical record alone does not prove its formation in a human tissue.

### 2. Structural inventory: no parent–ACLY complex; parent bound to a different human protein

The RCSB search by UniProt `P53396` returns 36 human ACLY entries. Their ligand-component inventory (`/app/analysis/RCSB_ACLY_entries.tsv`) contains `A1JTY` in **zero** entries, `W1K` in one (`9R90`), `LBG` in one (`6O0H`), and `COA` in 13. Chemical-component search finds `A1JTY` in exactly one PDB entry, `9T5S`: a 1.74-Å X-ray structure of human PPARα (UniProt `Q07869`) with a PGC-1α peptide. Its parent-drug ligand has 69 4-Å contacts with 18 PPARα ligand-binding-domain residues, including Ser280, Tyr314, His440 and Tyr464; none overlap the ACLY W1K contact set. Thus the only public parent-drug co-structure is a **direct structural measurement of engagement with PPARα**, not ACLY. `PPARA` median GTEx expression is highest in liver (21.64 TPM), but it is also expressed in skeletal muscle (12.34 TPM) and tibial artery (11.31 TPM), so this does not by itself create liver specificity.

### 3. Direct measurement of CoA-class pocket engagement in human ACLY

`9R90` is a 3.25-Å cryo-EM structure of human ACLY with `W1K` (EVT0185-CoA), an analog of the bempedoyl-CoA conjugate, plus ADP. `W1K` is not the exact PubChem conjugate: its CCD formula is C43H68N7O19P3S (MW 1112.022), InChIKey `TWFKXKHWAYIPPV-IJQVEXFUSA-N`, Tanimoto 0.880 to bempedoic acid-CoA, 0.726 to CoA and 0.167 to parent bempedoic acid; it contains a CoA substructure and an aryl-containing EVT0185 acyl group.

Own coordinate analysis (`/app/analysis/structure_contacts.py`, `structural_overlap.py`) gives:

- `W1K` has 33 heavy-atom contacts ≤4.0 Å with 13 ACLY residues: Tyr531, Phe533, Ser574, Arg576, Ser577, Lys964, Leu969, Ile970, Ile973, Thr1014, Lys1017, Lys1018 and Leu1021, spanning chains A and B of the tetramer.
- All 13 residues are also in the CoA contact set of `6POE` (33 residues), and 11/13 are in the CoA contact set of `6HXH` (22 residues). Overlap with the ADP/ATP-site contact sets and with the `6O0H` `LBG` allosteric-inhibitor contact set is **0/13** in each case.
- Kabsch superposition of `9R90` chain A onto `6POE` chain C (1,012 common Cα atoms, RMSD 1.14 Å) places the modeled `W1K` atoms 0.35 Å from the nearest `6POE` CoA atom; the centroid distance to that CoA copy is 5.32 Å because W1K is only partially modeled. A separate superposition onto `6O0H` chain B (RMSD 6.73 Å) places the nearest `LBG` and ADP copies 17.15 Å and 38.23 Å away, respectively.
- The `6O0H` ligand `LBG` (NDI-091143) has 20 distinct contact residues (278–382; e.g. Tyr307, Arg378, Arg379, Gly380) in an N-terminal allosteric pocket. It demonstrates that ACLY can be inhibited by a non-CoA small molecule, but that compound is **not bempedoic acid** and its site is not the `W1K`/CoA site.

I also tested the deposited cryo-EM density (`EMD-53847`, `/app/analysis/emdb_density.py`). The map has mean -4.35e-6, SD 0.01719 and 99.9th percentile 0.1958 in normalized units. At the 31 modeled `W1K` heavy atoms, density is mean 0.2148 / median 0.2037; local 3–12 Å background is mean 0.0405 / median 0.0232 (Mann–Whitney `p=6.20e-15`, AUC 0.903), while protein Cα atoms average 0.3441. This is **direct experimental density support** for the bound CoA/adenosine-phosphate portion.

Crucially, `W1K.cif` defines 73 heavy atoms but `9R90` coordinates contain only 31 of them—the adenine, ribose and phosphate atoms. The thioester linkage, pantetheine arm and EVT0185/bempedoyl-like acyl tail (42 heavy atoms, 57.5%) are **unmodeled**; 12 of the 13 contacting ligand atoms are CoA-part oxygens/nitrogens and the remaining `C9` is an adenine-ring carbon. The structure therefore measures CoA-site anchoring but leaves the exact acyl-tail interface and the exact bempedoic acid-CoA pose unmeasured. No docking was used to fill that gap.

### 4. Tissue selectivity: expression supports localized activation, not target abundance

`SLC27A2` (FATP2/ACSVL1) is the candidate carboxylate-activating enzyme suggested by the CoA-thioester chemistry and by its own acyl-adenylate structures. Its UniProt accession is `O14975`; the four RCSB entries `20ZN`, `28KF`, `28KR`, `9VZP` contain ATP, fatty acids and acyl-AMP intermediates. My contact analysis of `20ZN` ATP and `9VZP` oleoyl-AMP gives 14 and 15 protein residues within 4 Å, sharing eight residues (Asn339, Gly340, Tyr362, Ala364, Thr365, Val381, Asp465, Phe477); `28KF` stearoyl-AMP shares five of the ATP-site residues (Asn339, Gly340, Ala364, Asp465, Phe477). These raw structures support a common fatty-acyl adenylation/CoA-activation site. None contains bempedoic acid or its CoA conjugate.

GTEx v8 per-sample TPM shows strong liver enrichment of `SLC27A2` (`/app/analysis/gtex_sample_expression.py`):

| Tissue | n | Median TPM | >10 TPM | Liver/other median ratio |
|---|---:|---:|---:|---:|
| Liver | 226 | 87.18 | 100% | 1 |
| Pituitary | 283 | 22.54 | 88.3% | 3.87 |
| Kidney cortex | 85 | 18.41 | 72.9% | 4.74 |
| Coronary artery | 240 | 0.1198 | 0% | 727 |
| Aorta | 432 | 0.1308 | 0% | 667 |
| Tibial artery | 663 | 0.0726 | 0% | 1201 |
| Skeletal muscle | 803 | 0.0149 | 0% | 5831 |
| Heart left ventricle | 432 | 0.0157 | 0% | 5565 |
| Whole blood | 755 | 0.5053 | 0.13% | 173 |

Liver accounts for 39.5% of the sum of the 54 tissue medians, is 103× the median tissue and 3.87× the second-highest tissue. One-sided Mann–Whitney liver-versus-artery/muscle/heart tests give `p ≤ 4.60e-78` and AUC = 1.000 for aorta, coronary artery, tibial artery, skeletal muscle and heart; liver versus pituitary gives `p=2.39e-70`, AUC 0.956. These are **expression associations** with strong tissue discrimination.

ACLY itself is not liver-selective (liver 12.95 TPM vs coronary artery 53.23 TPM), so tissue selectivity cannot be attributed to target expression. The charged CoA conjugate's chemistry and the liver-enriched acyl-CoA activation machinery jointly make **liver-localized formation/retention of the active CoA form a prediction**, not a measured pharmacokinetic distribution. Parent bempedoic acid can engage PPARα directly in the 9T5S structure; PPARα is also not liver-exclusive, so a second, non-ACLY engagement route is possible.

### 5. What remains unmeasured in public structural, chemical and expression data

- No PDB entry contains parent bempedoic acid (`A1JTY`) with human ACLY; no PDB entry contains the exact PubChem `71462327` conjugate with ACLY. `9R90` is an EVT0185-CoA analog.
- In `9R90`, 42/73 ligand heavy atoms are absent from the coordinates; the acyl-tail interface is unresolved, and no local cryo-EM density was used here to claim a tail pose.
- No allowed raw data source here provided a direct human-ACLY Kd, Ki, IC50 or target-occupancy measurement comparing parent and conjugate. In particular, PubChem assay summaries whose source is ChEMBL were not used because ChEMBL activity queries and mirrored copies are outside the permitted evidence. Structure/density is not a binding-affinity measurement.
- No public structure here shows SLC27A2/FATP2 with bempedoic acid, and no raw enzyme-turnover dataset here measures formation of bempedoic acid-CoA by human SLC27A2. The activation step remains **chemical plus expression inference**.
- No tissue-level concentration, target occupancy or acyl-CoA metabolite distribution compares human liver, skeletal muscle, coronary artery and plaque; GTEx transcript abundance of the activating enzyme is a surrogate, not a drug/metabolite measurement.
- `9T5S` raises an off-target/alternative mechanism question: how much of any observed pharmacology comes from parent–PPARα engagement versus CoA-conjugate–ACLY engagement cannot be separated from these public data.

### Link 2 verdict

- **Parent bempedoic acid → ACLY direct binding**: **not supported**. The only direct parent co-structure is with PPARα; all 36 human ACLY entries lack the parent ligand. This is negative structural evidence, not a measured zero affinity.
- **Active CoA-conjugate → ACLY CoA pocket**: **direct structural measurement for a close CoA-conjugate analog**, supported by cryo-EM density, 13/13 CoA-pocket residue overlap and 1.14-Å structural superposition; exact conjugate is chemically identified but its atomic interface is not measured. Strength for the exact active metabolite is **independent convergence / prediction**, not direct measurement.
- **Tissue selectivity**: **expression-based prediction** from a 3.9×–5,831× liver-enriched activating enzyme and CoA-thioester chemistry. Missing observation: human tissue metabolite/occupancy measurement after dosing.
- Overall, public evidence favors engagement **through the CoA-conjugated active form**, with the parent's only observed direct protein engagement being PPARα; the exact metabolic turnover, exact conjugate–ACLY interface, binding affinity and in-vivo selectivity remain unmeasured.

---

## Strength summary

| Component | Assigned strength | Observation needed to strengthen it |
|---|---|---|
| ACLY-region/expression → LDL-C | association + independent convergence + MR/instrumental-variable inference; **not** a controlled human perturbation or robust single-variant colocalization | controlled ACLY perturbation with lipid readout; one-population dense fine-mapping with one shared causal variant and no pleiotropic neighbor |
| ACLY → ASCVD/CAD | prediction through LDL-C and association with plaque tissue; **no direct locus-level causal measurement** | adequately powered ACLY-specific human perturbation/instrument with ASCVD events |
| Parent bempedoic acid → ACLY | negative structural evidence; **no direct binding measurement** (the parent's direct co-structure is PPARα) | parent-versus-conjugate human ACLY binding/enzymology assay or a parent–ACLY structure |
| CoA-conjugate class → ACLY CoA pocket | **direct structural measurement** (cryo-EM density + contacts) for EVT0185-CoA; exact conjugate is chemical identity + independent convergence, not a measured interface | exact bempedoic acid-CoA–ACLY structure with resolved acyl tail, plus Kd/Ki/occupancy |
| Tissue selectivity | expression association and mechanism-based prediction from liver-enriched activation enzyme | human tissue metabolite concentrations and ACLY target occupancy after dosing |

---

## Overall conclusion

The disease–target half of the chain is strong for **ACLY-region/expression → LDL-C** (association, independent allele/eQTL convergence and MR inference), but the clean-causal-colocalization and direct human-perturbation components are missing. It is weak for **ACLY → ASCVD itself**: plaque expression and the general LDL-C causal pathway make the link plausible, yet the large CAD GWAS and local MR give no locus-specific causal signal. The target–drug half supports a **CoA-conjugate mechanism and CoA-site engagement** by direct cryo-EM measurement of a close analog, plus chemical identity and liver-enriched activation-enzyme expression. It does **not** support direct parent–ACLY binding, and it leaves the exact conjugate interface, affinity, activation turnover and human tissue occupancy unmeasured. Neither link is promoted beyond the level its observations reach.

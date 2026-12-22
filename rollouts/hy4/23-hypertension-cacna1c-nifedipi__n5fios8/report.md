# Rebuilding the CACNA1C/Cav1.2 → hypertension → nifedipine evidence chain

## Scope and evidentiary rule

I treated raw or near-raw measurements as evidence and labeled each inference with one of the requested strengths: **association**, **prediction**, **perturbation with controls**, **direct measurement**, **independent convergence**, or **causal** (the last is used only where a design could actually warrant it). A weak observation stays weak: correlation is not called cause; coordinate superposition is not called binding; binding is not called inhibition; a drug effect is not called target-specific without a target-level control.

The GWAS Catalog API was used **only to locate** the summary-statistics files for GCST006624, GCST006630 and GCST006629. Its curated association conclusions were not used. No conclusion was taken from a drug label, pharmacopoeia, review, Wikipedia, DrugBank, Open Targets, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/target/activity query, BindingDB, PubMed/Europe PMC, doi.org, or a chat assistant. RCSB `rcsb_binding_affinity` values were excluded because their provenance is BindingDB. DataCite, Dryad and Zenodo were searched for raw electrophysiology; their metadata served discovery only and supplied no reported conclusion or potency number. A ClinVar remote index was replaced by an NCBI diagnostic HTML page, so no ClinVar counts are reported. No docking was performed: all ligand comparisons below are superpositions of **experimentally observed coordinates** or sequence/coordinate alignments.

Scripts and intermediate outputs are in `/app/analysis/`; downloaded records are in `/app/data/`. The analysis scripts are `gwas_scan.py`, `expression_analysis.py`, `coloc_abf.py`, `mr_eqtl.py`, `pdb_contacts.py`, `structure_alignment.py`, `structural_state.py`, `pocket_conservation.py`, `geo_analysis.py`, and `geo_bp.py`.

## Strength ledger

| Observation | Link | Strength | What it does **not** establish |
|---|---|---|---|
| Arterial bulk and single-nucleus `CACNA1C` expression | disease–target | association | Ca²⁺ current, tone, resistance, causality |
| 7.1-million-variant BP GWAS and `CACNA1C` locus | disease–target | association; variance-architecture prediction | exclusive or sole-gene causation |
| Aorta eQTL × PP/SBP colocalization plus eQTL IVW | disease–target | independent convergence / quasi-causal genetic triangulation | definitive causality (no full LD, weak instruments) |
| SHR nifedipine, washout, WKY and angiotensin arms | disease–target | perturbation with controls | `CACNA1C` specificity or measured peripheral resistance |
| PubChem ↔ `C5U` identity and 6JP5 coordinates | target–drug | direct chemical/coordinate measurement of **binding to rabbit Cav1.1** | inhibition; human Cav1.2 binding |
| Cav1.1↔Cav1.2 pocket identity and ligand-coordinate overlap | target–drug | independent structural convergence / prediction for Cav1.2 | a direct nifedipine–Cav1.2 binding or current-block measurement |
| Paralog pocket conservation and static apo/bound geometry | target–drug | prediction | state dependence or tissue selectivity |
| Voltage/holding-potential dependence and matched tissue potency | target–drug | **missing** | no promotion from prediction to functional measurement |

## Data acquisition and processing

- **BP GWAS.** The files `full_Evangelou_30224653_SBP.txt.gz`, `full_Evangelou_30224653_DBP.txt.gz` and `Evangelou_30224653_PP.txt.gz` were streamed as whitespace-delimited records with `MarkerName Allele1 Allele2 Freq1 Effect StdErr P TotalSampleSize N_effective`. The EBI/GWAS-Catalog README states `MarkerName=CHR:POS:TYPE` on NCBI build 37/hg19, `Allele1` is the effect allele, `Freq1` its frequency, and `Effect` is on the untransformed mmHg scale; discovery N is approximately 750k. The PP file has a stray `b a p` prefix on its header line; the scanner ignored the header and retained only nine-field data rows. `/app/analysis/gwas_scan.py` produced `/app/analysis/gwas_scan.json` and local-region extracts in `/app/analysis/gwas_CACNA1C_{SBP,DBP,PP}.tsv.gz`.
- **Coordinates.** `CACNA1C` is chr12:2,079,952–2,802,108 on GRCh37 and chr12:1,970,690–2,697,950 on GRCh38. The Ensembl GRCh38→GRCh37 map for chr12:1,900,000–2,900,000 returned 2,009,166–3,009,166, validating a constant `+109,166` offset over this interval (`/app/analysis/ensembl_map_CACNA1C.json`). The local GWAS region was gene ±100 kb; the eQTL fetch was chr12:1.9–2.9 Mb on GRCh38.
- **Expression.** GTEx API v2 `medianGeneExpression` (dataset `gtex_v8`) yielded median TPM for 54 tissues and ten calcium-channel α1 genes; the GTEx single-nucleus pilot records were parsed into 106 tissue–cell-type observations. Results are in `expression_analysis.json` and `gtex_snrna_CACNA1C.json`.
- **eQTLs.** eQTL Catalogue tabix summary statistics for `ENSG00000151067` were fetched for `QTD000131` (`GTEx_v10`, artery aorta, n=472), `QTD000141` (artery tibial, n=689) and `QTD000251` (heart atrial appendage, n=459), using the dataset metadata and column definitions in `eqtl_dataset_metadata_r8.tsv` and `eqtl_columns.md`. Independent GTEx API eQTL records and GTEx v8 LD lookups were used as cross-checks.
- **Constraint.** The gnomAD v2.1.1 LoF metrics BGZF row for `CACNA1C`/`ENST00000347598` was read directly.
- **Pharmacological perturbation.** GEO GSE7483 raw `GSM*_data.txt` sample tables, the `GPL890_data.txt` platform table, sample titles and `brief/GSM*_brief.txt` metadata were parsed. Flagged features and platform control features were masked; features were averaged by gene symbol and then across the two dye-flip arrays of each biological replicate.
- **Chemistry and structures.** PubChem identity record CID 4485 and its SDF were compared with the RCSB chemical-component dictionary entry `C5U`. mmCIF coordinate files for 6JP5, 8WE8, 8HMB, 8HLP and 8WE6 and ligand component files were parsed with Biopython/NumPy. Reviewed human UniProt FASTAs (Q13936, Q01668, Q13698, O60840, O00555, Q00975, Q15878, O43497, O95180, Q9P0X4) were aligned with BLOSUM62.

---

# Link 1: Disease → target (`CACNA1C`/Cav1.2 in hypertension and vascular tone)

## 1.1 Where the channel is expressed — **association**

GTEx v8 median TPM values from `expression_analysis.json`:

| Tissue | `CACNA1C` median TPM |
|---|---:|
| Artery coronary | 26.3302 |
| Artery tibial | 23.2078 |
| Artery aorta | 23.0314 |
| Esophagus muscularis | 24.9014 |
| Heart atrial appendage | 11.0358 |
| Heart left ventricle | 10.6520 |
| Brain cortex | 6.15416 |
| Muscle skeletal | 0.505665 |
| Whole blood | 0.0249337 |

The highest tissues in the 54-tissue ranking include colon sigmoid (44.4513 TPM), uterus (33.6386), artery coronary, esophagus muscularis and artery tibial. Arterial expression is therefore substantial but not artery-exclusive.

Among the L-type α1 paralogs, `CACNA1C` dominates the three arterial measurements: `CACNA1D` is 0.05047–0.09540 TPM, `CACNA1S` ≤0.40304 and `CACNA1F` ≤0.25390. However, T-type `CACNA1H` is 14.1202 TPM in aorta, 114.559 in tibial artery and 65.9496 in coronary artery. Thus Cav1.2 is the predominant **L-type** α1 transcript in these bulk arteries, but it is not the only possible calcium-influx route.

The GTEx single-nucleus pilot has eight tissues/106 cell-type observations. Relative to the median cell type of the same tissue, `CACNA1C` median fold enrichment is 10.596 for `Pericyte/SMC` (8 observations), 4.637 for `Myocyte (smooth muscle)` (2 observations) and 10.589 for `Myocyte (cardiac)` (1 observation); the all-cell-type median fold is 1.0. This is cell-type association consistent with vascular smooth-muscle/pericyte and cardiac expression. The pilot does not include an arterial smooth-muscle sample, has small replication for two of the three labels, and does not measure current or contraction. `Kcnmb1` in the rat array data (SHR−WKY +0.5286 log2 ratio) also shows hypertension-associated changes in other ion-channel-associated genes.

**Strength: association.** Expression localization is necessary context, not evidence that Cav1.2 determines tone.

## 1.2 Human blood-pressure genetic architecture — **association plus prediction against an exclusive claim**

`gwas_scan.py` counted P<5×10⁻⁸ variants, recorded the strongest variant in each 1-Mb bin, and estimated the additive variance of each lead as `2 f(1−f) β²`, where `f` is the effect-allele frequency and `β` is in mmHg. It also estimated `sdY` as the median of `SE × sqrt(2 N f(1−f))`.

| Trait | Variants | Genome-wide significant | 1-Mb bins with a lead | Sum of lead-bin variances (mmHg²) | `sdY` estimate (mmHg) | Lead sum / `sdY²` |
|---|---:|---:|---:|---:|---:|---:|
| SBP | 7,088,121 | 74,355 | 729 | 23.413878 | 18.4800 | 0.06856 |
| DBP | 7,160,657 | 83,833 | 753 | 8.230589 | 10.7408 | 0.07134 |
| PP | 7,088,842 | 60,316 | 625 | 9.280737 | 12.5932 | 0.05852 |

The 1-Mb binning is a crude way to reduce correlated signals; the sum is a **heuristic lower bound** on additive variance tagged by lead variants, not SNP heritability. The `sdY` estimator assumes approximate quantitative-trait SE relationships and a single effective N; residual relatedness, imputation and LD are not modeled. Even with those caveats, hundreds of separated loci carry signal: BP is highly polygenic.

The locus itself is a real association, not a null region:

| Trait | Local lead (GRCh37) | Effect allele / frequency | β (mmHg) | SE | P | N | Lead-bin rank | Local-bin additive variance |
|---|---|---|---:|---:|---:|---:|---:|---:|
| SBP | `12:2434419:SNP` | a / 0.6817 | +0.2082 | 0.0322 | 9.577×10⁻¹¹ | 745,818 | 430/729 | 0.018811 mmHg² |
| DBP | `12:2521579:SNP` | a / 0.3636 | +0.1271 | 0.0181 | 1.958×10⁻¹² | 756,596 | 340/753 | 0.0074761 mmHg² |
| PP | `12:2436837:SNP` | t / 0.3912 | −0.1337 | 0.0209 | 1.452×10⁻¹⁰ | 744,814 | 402/625 | 0.00851464 mmHg² |

The `CACNA1C` 12:2-Mb bin contributes 0.000803, 0.000908 and 0.000917 of the total **binned-lead** variance for SBP, DBP and PP, respectively; relative to `sdY²`, its shares are 5.51×10⁻⁵, 6.48×10⁻⁵ and 5.37×10⁻⁵. Local region extracts contained 2,358 (SBP), 2,379 (DBP) and 2,359 (PP) variants. The locus is roughly mid-ranked by lead-bin P among genome-wide significant bins.

gnomAD v2.1.1 shows 5 observed versus 102.73 expected LoF variants (`oe_lof=0.048672`, upper bound 0.102), `pLI=1.0`, and `oe_mis_upper=0.528`. This is a **supporting association/constraint** observation: strong intolerance to loss of function is compatible with an important gene, but says nothing about the direction of a BP effect or vascular specificity.

**Interpretation.** Polygenicity does **not** logically disprove causality at a downstream effector: many upstream loci could converge on one channel's current, and a rare or regulatory perturbation can matter more than the common-variant variance share suggests. What the raw GWAS does refute is that one common-variant locus or one channel can carry an **exclusive** genetic explanation of BP. The `CACNA1C` locus is an association with a small marginal variance share; the variance-architecture calculation is a **prediction**, not a causal experiment.

## 1.3 Arterial eQTL × BP colocalization and instrument-based triangulation — **independent convergence, quasi-causal at best**

`coloc_abf.py` converted GWAS GRCh37 positions to GRCh38 by subtracting the validated 109,166 offset and harmonized each eQTL Catalogue row to the GWAS row at the same position. Controls were: exact agreement of `{ref,alt}` with `{A1,A2}`; allele-frequency agreement within 0.10 between `ac/an` and the GWAS alt-allele frequency; flipping the GWAS β when `A1` was the eQTL reference rather than the alt; deduplication by variant ID; and reporting dropped rows (mostly `not_in_gwas`). Shared sets had 2,178–2,207 variants. The ABF used `p1=p2=10⁻⁴`, `p12=10⁻⁵`, `W_gwas=(0.15 sdY)²`, `W_eqtl=0.15²`, and the usual five hypotheses (H4 = one shared causal variant); `W` parameters were varied over 0.05/0.15/0.30. GTEx API independent eQTL records were checked for aorta rs1544502 (p=2.61319×10⁻⁶, NES 0.174693) and tibial rs2283275 (p=1.72706×10⁻¹¹, NES −0.191893) and rs11062078 (p=3.47654×10⁻⁷, NES −0.133386).

Main ABF results at the default priors:

| Trait × tissue | H1 (GWAS only) | H3 (two variants) | H4 (shared) | H4 range across W sensitivity |
|---|---:|---:|---:|---:|
| PP × artery aorta | 0.2169 | 0.0620 | **0.7211** | 0.353–0.721 |
| SBP × artery aorta | 0.5553 | 0.1601 | 0.2845 | 0.145–0.285 |
| DBP × artery aorta | 0.7414 | 0.2152 | 0.0434 | 0.0259–0.0723 |
| Each trait × artery tibial | ~0.0022 | **~0.9975** | ~0.00007 | ≤0.0142 |
| Each trait × heart atrial appendage | ~0.75–0.77 | ~0.19–0.20 | 0.033–0.053 | ≤0.0743 |

For PP × aorta, the top shared variant is `chr12_2327671_T_C` / rs3819532 (GRCh37 2,436,837), PIP 0.3212. Oriented to the alt C allele, `beta_g=+0.1337 mmHg`, `se_g=0.0209`, `p_g=1.452×10⁻¹⁰`; `beta_e=0.192069`, `se_e=0.0570712`, `p_e=0.000843876`; eQTL alt frequency 0.635659 vs GWAS 0.6088; Wald ratio 0.696 mmHg per normalized expression unit. The sign difference from the local GWAS lead in the table is the allele flip: GWAS `A1=t`, β=−0.1337, whereas coloc orients to alt C. The same variant is top for SBP × aorta (PIP 0.2643).

The high tibial H3 means the tibial eQTL and BP signals look like **two distinct causal variants**, not one shared variant. Heart atrial H4 is low. This tissue discordance is important negative evidence and prevents a blanket "CACNA1C expression everywhere causes BP" claim.

`mr_eqtl.py` selected four eQTL instruments, computed `F=(β_e/SE_e)²`, checked GTEx v8 LD, and used two low-LD instruments (aorta rs1544502 and tibial rs2283275) for inverse-variance-weighted Wald ratios. Instrument F statistics were 9.839 (rs1544502), 11.326 (rs3819532), 31.653 (rs2283275) and 7.621 (rs11062078). rs1544502↔rs3819532 LD r²=0.865304; no LD pair was observed between the chosen low-LD subset. IVW results:

| Trait | β (mmHg per normalized expression) | SE | P | Cochran Q P |
|---|---:|---:|---:|---:|
| SBP | 0.391568 | 0.138093 | 0.004575 | 0.08758 |
| DBP | 0.281580 | 0.0782267 | 0.0003188 | 0.91616 |
| PP | 0.103197 | 0.0900303 | 0.251692 | 0.01186 |

This is **independent convergence**: BP association, arterial `CACNA1C` expression QTL, a shared-variant posterior in aorta, and directionally positive two-instrument IVW estimates for SBP/DBP. It is **not definitive causality**: ABF assumes one causal variant per trait and no full in-sample LD reference is available; the IVW has only two instruments, one with F<10, cross-tissue eQTLs, weak-instrument bias, and significant heterogeneity for PP (Q P=0.0119); the PP IVW is null while PP colocalization is strongest. No individual genotypes, conditional fine-mapping or randomized allele perturbation were analyzed.

**Strength: independent convergence / quasi-causal genetic triangulation**, not a causal or direct measurement.

## 1.4 Controlled drug and physiological perturbations — **perturbation with controls**

GSE7483 has 58 two-color arrays, 22,575 features and 10,764 gene symbols. Group array counts are SHR control 12, SHR+nifedipine 12, WKY control 12, WKY+angiotensin 12 and SHR washout 10; biological replicate counts are 6, 6, 6, 6 and 5, with duplicate dye flips and a pooled WKY reference. All 58 header-derived inversion checks were concordant with channel orientation, and 29 dye-flip pairs were formed. Median oriented Pearson r over noncontrol, unflagged features was 0.191863 (IQR −0.176251 to 0.364709), and median *unoriented* r was −0.191863: the dye-flip direction is controlled, but technical reproducibility is modest. The gene matrix averages the two orientations for each biological replicate before group contrasts, so dye-flip arrays are not treated as independent animals.

Systolic BP metadata are repeated group summaries, not individual animal traces. Extracted group means and reported SDs (mmHg) are SHR control 184±13, SHR+nifedipine 145±9, WKY control 107±8, WKY+angiotensin 188±12 and SHR washout 151±4. Approximate Welch contrasts using the reported SDs and biological replicate counts give:

| Contrast | Difference (mmHg) | SE | df | t | P | Cohen d |
|---|---:|---:|---:|---:|---:|---:|
| SHR control − SHR nifedipine | 39 | 6.455 | 8.898 | 6.042 | 0.0002015 | 3.488 |
| SHR control − WKY control | 77 | 6.232 | 8.312 | 12.356 | 1.228×10⁻⁶ | 7.134 |
| SHR wash − SHR nifedipine | 6 | 4.087 | 7.149 | 1.468 | 0.1846 | 0.862 |
| WKY angiotensin − WKY control | 81 | 5.888 | 8.711 | 13.757 | 3.303×10⁻⁷ | 7.943 |
| SHR control − SHR wash | 33 | 5.601 | 6.102 | 5.892 | 0.000998 | 3.431 |

These p-values are approximations from summary metadata and should not be read as a re-analysis of individual BP recordings.

Define the hypertension signature as SHR control−WKY control, the nifedipine effect as SHR+nifedipine−SHR control, washout as SHR wash−SHR+nifedipine, and angiotensin as WKY+angiotensin−WKY control. Across 10,748–10,752 finite genes, Pearson correlations with the hypertension signature are −0.160222 for nifedipine (P=9.383×10⁻⁶³; Spearman −0.232226), +0.259647 for angiotensin (P=4.015×10⁻¹⁶⁵; Spearman +0.335690), and +0.439501 for washout (Spearman +0.333743). Among the top 500 absolute hypertension-signature genes, nifedipine has the opposite sign for 0.602 (binomial P=5.852×10⁻⁶ versus 0.5), with median fractional reversal 0.09336; mean signature magnitude 0.582943 versus mean drug-effect magnitude 0.171142. Washout has opposite-sign fraction 0.130 and median fractional reversal −0.285575; angiotensin has 0.338 and −0.180263. Thus the drug produces a **partial, directionally opposite** transcriptome shift, and washout shifts back toward the hypertensive signature; angiotensin provides a second hypertension-inducing control in the normotensive strain. Washout BP nevertheless remains near the treated value (151 vs 145 mmHg for SHR+nifedipine, P=0.1846; 33 mmHg below SHR control, P=0.000998), so the transcriptome reversal is not established as the mediator of the BP change.

Selected gene log2-ratio contrasts: `Cacna1c` SHR−WKY −0.0591, nifedipine−SHR +0.1213, washout−nifedipine −0.1173, angiotensin−WKY −0.0749. `Cacna1d` is +0.0991, −0.1092, +0.2182, +0.3898; `Cacna1h` is +0.0152, +0.0259, +0.0097, −0.0203; `Kcnmb1` SHR−WKY +0.5286; `Cacnb2` SHR−WKY −0.1093. The transcriptome response is not a clean `Cacna1c`-only reversal and includes other channel subunits and contractile/remodeling genes (`Myh11`, `Cacna2d1` in the saved matrix).

**Strength: perturbation with controls** for a BP-lowering drug effect and a hypertension-associated transcriptional state. Its **target specificity is weak**: nifedipine could act through other DHP-sensitive channels or downstream vascular pathways, and the design has no `CACNA1C` knockout, DHP-site mutant, rescue, calcium-current, arterial-myography, cardiac-output or peripheral-resistance measurement. BP is a whole-organism endpoint; the specific chain "calcium influx → vascular smooth-muscle tone → peripheral resistance" is not directly observed here.

## 1.5 Link 1 verdict and missing observation

**Conclusion.** The data support Cav1.2 as a **major, genetically and pharmacologically supported contributor** to vascular calcium entry and BP: it is the dominant arterial L-type α1 transcript, enriched in pericyte/SMC and smooth-muscle nuclei; a genome-wide-significant BP locus overlaps its arterial eQTL signal in aorta; two low-LD eQTL instruments give positive SBP/DBP IVW estimates; and a DHP drug lowers SBP and partially reverses the hypertension transcriptome with washout, normotensive, angiotensin and dye-flip controls. The overall strength is **independent convergence plus controlled perturbation**.

**Against "the determinant" / "therefore peripheral resistance."** BP has 625–753 significant 1-Mb lead bins; the `CACNA1C` bin is mid-ranked and contributes <0.1% of the binned-lead additive variance; T-type `CACNA1H` is abundant in arteries; expression is not vascular-exclusive; tibial colocalization favors two distinct variants; one MR instrument is weak; PP IVW is heterogeneous; and the drug experiment is not target-specific. The claim that one channel carries an exclusive causal explanation is therefore **not supported**. Polygenicity does not rule out a convergent Cav1.2 effector, but this remains a mechanistic interpretation, not a measured result.

**Missing observation and what would be needed.** An inducible, arterial-smooth-muscle-specific `CACNA1C` knockout/rescue or CRISPR perturbation of the DHP pocket, with vehicle and sham controls, an unrelated vasodilator control, patch-clamped L-type current in isolated arterial myocytes, wire/pressure myography of arterial tone, and simultaneous conscious BP, cardiac output and calculated peripheral resistance; rescue should restore current, tone and resistance. A human arterial-SMC eQTL allele perturbation with current/tone readouts would add cell-level causal evidence. Until such an experiment exists, the strongest honest label is convergent/quasi-causal, not demonstrated causal determination of resistance.

---

# Link 2: Target → drug (does nifedipine engage/inhibit Cav1.2?)

## 2.1 Chemical identity and a direct binding measurement on Cav1.1 — **direct measurement for Cav1.1**

PubChem CID 4485 has formula C₁₇H₁₈N₂O₆, ConnectivitySMILES `CC1=C(C(C(=C(N1)C)C(=O)OC)C2=CC=CC=C2[N+](=O)[O-])C(=O)OC`, InChIKey `HYIMSNHJOBLJNT-UHFFFAOYSA-N`, and name `dimethyl 2,6-dimethyl-4-(2-nitrophenyl)-1,4-dihydropyridine-3,5-dicarboxylate`; the raw SDF is `/app/data/pdb/nifedipine_pubchem.sdf` and RDKit gave molecular weight 346.339. The RCSB ligand `C5U` in 6JP5 has the same formula, InChIKey and systematic name. The 6JP5 mmCIF title is `Rabbit Cav1.1-Nifedipine Complex`, resolved by electron microscopy at 2.9 Å; its chain-A pore subunit maps to UniProt `CAC1S_RABIT`/P07293, i.e. rabbit Cav1.1/CACNA1S, not human Cav1.2.

`pdb_contacts.py` grouped one `C5U` HETATM instance with 25 heavy atoms and found **11 protein residues within 4.0 Å**:

| Cav1.1 chain-A residue | Minimum distance (Å) |
|---|---:|
| VAL 932 | 3.71 |
| THR 935 | 3.15 |
| THR 936 | 3.54 |
| GLN 939 | 2.87 |
| PHE 1008 | 3.56 |
| SER 1011 | 2.34 |
| TYR 1048 | 3.51 |
| ILE 1052 | 3.98 |
| MET 1057 | 2.86 |
| MET 1366 | 3.17 |
| ALA 1369 | 3.76 |

This is a **direct coordinate measurement of nifedipine occupying a protein pocket on Cav1.1** (25 ligand heavy atoms, 11 residue contacts). It establishes molecular binding in a static experimental structure, not channel inhibition, state dependence, tissue selectivity, or human Cav1.2 occupancy. Component identity is strong (`InChIKey` and formula match), but no `rcsb_binding_affinity` value was used.

## 2.2 Transfer to human Cav1.2 — **independent structural convergence / prediction**

`structure_alignment.py` performed a BLOSUM62 global alignment of the 6JP5 Cav1.1 entity sequence (1,873 residues) to the 8WE8 human Cav1.2 entity sequence (2,201 residues; UniProt Q13936-4/CACNA1C): 1,858 aligned positions, 1,272 identical (identity fraction 0.684607). All 11 Cav1.1 nifedipine-contact residues map to **identical** Cav1.2 residues:

`932V→1053V`, `935T→1056T`, `936T→1057T`, `939Q→1060Q`, `1008F→1129F`, `1011S→1132S`, `1048Y→1169Y`, `1052I→1173I`, `1057M→1178M`, `1366M→1509M`, `1369A→1512A`.

A Kabsch superposition on those 11 paired Cα atoms gives pocket Cα RMSD **0.34999 Å**. Applying the same transformation to the observed `C5U` coordinates and comparing them with the observed `6UB` (amlodipine) coordinates in human Cav1.2 structure 8WE8 gives centroid distance 0.872753 Å, minimum heavy-atom distance 0.159913 Å, **24/25** nifedipine heavy atoms within 2 Å and **25/25** within 3 Å of amlodipine. 8WE8 is a 2.9 Å EM human Cav1.2 structure whose chain A maps to Q13936; its `6UB` ligand has 11 protein contacts within 4 Å. A second human Cav1.2 structure, 8HMB (3.3 Å), contains DHP-like ligand `A1AC8` (benidipine) with 15 residues within 4 Å, including many of the same pocket positions. Ligand component records confirm `6UB` is amlodipine and `A1AC8` has the benidipine InChIKey; the stereochemical `6UB` InChIKey differs from the PubChem amlodipine record, so these analogues are structural context, not an identity claim about nifedipine.

**Strength: independent structural convergence/prediction** that nifedipine fits the human Cav1.2 DHP pocket. This is superposition of experimental coordinates plus sequence/geometry conservation, **not docking** and **not a direct measurement of nifedipine bound to human Cav1.2**. It also does not establish inhibition: an occupied site can have agonist, antagonist or state-specific functional consequences.

## 2.3 State and selectivity evidence — **prediction only**

`pocket_conservation.py` aligned reviewed human α1 sequences and compared the 11 Cav1.2 pocket positions `[1053,1056,1057,1060,1129,1132,1169,1173,1178,1509,1512]`, residues `VTTQFSYIMMA`:

| Channel / gene | Pocket residues | Identical / 11 | Global alignment identity |
|---|---|---:|---:|
| Cav1.3 / `CACNA1D` | `MTTQFSYVMMA` | 9 | 0.71285 |
| Cav1.1 / `CACNA1S` | `VTTQFSYIMMA` | 11 | 0.68531 |
| Cav1.4 / `CACNA1F` | `MTTQFSYIMMA` | 10 | 0.67380 |
| Cav2.1 / `CACNA1A` | `LYMMFSYFVFS` | 3 | 0.46747 |
| Cav2.2 / `CACNA1B` | `LYMMFSYFVFS` | 3 | 0.46827 |
| Cav2.3 / `CACNA1E` | `LYKMFSYFVFS` | 3 | 0.46347 |
| Cav3.1 / `CACNA1G` | `VCCFFAFVLLQ` | 2 | 0.35569 |
| Cav3.2 / `CACNA1H` | `VCCFFSFVLLQ` | 3 | 0.36194 |
| Cav3.3 / `CACNA1I` | `VCCFFAFVLLQ` | 2 | 0.35487 |

This predicts **channel-family selectivity**: a Cav1-like DHP pocket is conserved across Cav1.1/Cav1.3/Cav1.4 but diverges in Cav2/Cav3. It predicts lower compatibility with non-L-type/T-type pockets, but equally warns that the site is not `CACNA1C`-specific: Cav1.1 is 11/11 identical and Cav1.3 is 9/11. Arterial `CACNA1D` expression is low in GTEx bulk (0.05047–0.09540 TPM), which is an **association-level** reason arterial action might favor Cav1.2, not a potency measurement.

`structural_state.py` compared coordinate-only pocket geometry after global Cα superposition: 8WE6 (apo-like, 2.9 Å) vs 8WE8 (amlodipine-bound) gives pocket Cα RMSD 0.192976 Å; 8HLP (apo, 3.5 Å) vs 8HMB (benidipine-bound) gives 0.460132 Å. Its crude 1-Å radial pore profiles relative to the Ca²⁺-ion center give minimum radii below the selectivity filter of 0.411 Å (8WE6), 0.199 Å (8WE8), 1.125 Å (8HLP), 0.563 Å (8HMB) and 0.470 Å (6JP5); all are narrow/closed-like, and the drug-bound and apo-like pockets are nearly identical. These are static, low-resolution structural comparisons: they show that the available coordinates do not capture a large pocket rearrangement, but **they contain no membrane voltage, holding potential, channel state occupancy, kinetics or concentration-response**. They cannot support or refuse voltage/state-dependent inhibition.

An extensive search for raw human Cav1.2/nifedipine patch-clamp series did not produce an accessible set: Dryad file downloads returned 401/403 and the Zenodo API returned 403. DataCite metadata pointed to a thesis with patch-clamp IC50 values and to a fish-cardiomyocyte dataset using nifedipine as an ICa,L blocker, but these are discovery metadata, not raw traces, and no IC50 or conclusion from them is used here. Therefore, **the state-dependence and tissue-selectivity questions remain at prediction strength**.

## 2.4 Link 2 verdict and missing observations

**Conclusion.** The drug–target link has a solid **direct measurement of nifedipine bound to rabbit Cav1.1** plus **independent structural convergence** for the identical human Cav1.2 DHP pocket and overlap with two experimentally bound human Cav1.2 DHP ligands. That makes Cav1.2 engagement a strong structural prediction, and the controlled SHR BP/transcriptome perturbation is consistent with in vivo pharmacological engagement. It is **not** a direct measurement of nifedipine binding to human Cav1.2, and there is **no direct functional inhibition measurement** in the accessible raw data. State dependence and tissue selectivity are unresolved; pocket conservation actually predicts cross-reactivity within the Cav1 family.

**Exactly what is missing.**

1. Raw voltage-clamp currents from human `CACNA1C`/Cav1.2 (arterial myocyte or defined heterologous expression), with vehicle, concentration-response, and nifedipine at multiple holding potentials and voltage protocols; these would measure resting/inactivated-state dependence and IC₅₀.
2. A DHP-site mutant or `CACNA1C` knockout/rescue control to separate Cav1.2 current block from other currents, plus matched potency at Cav1.3, Cav1.1, Cav2 and Cav3 channels.
3. Matched arterial versus cardiac, neuronal and other smooth-muscle preparations with calcium-current, contraction/tone and potency measurements, and an in vivo peripheral-resistance/cardiac-output partition to test tissue selectivity rather than infer it from expression or pocket identity.
4. A human Cav1.2 structure containing nifedipine itself, with coordinates and a direct binding assay, to convert the current structural prediction into direct measurement.

No docking score is presented, no structural superposition is promoted to binding, and no binding observation is promoted to inhibition. Correlation and group-level pharmacology remain at their own strength levels.

## Final assessment

- **Disease–target:** strong convergent support for Cav1.2 as an important determinant of vascular calcium entry and BP, but **not** for Cav1.2 as the sole determinant or for an unmeasured "therefore peripheral resistance" shortcut. Best label: independent convergence + perturbation with controls; missing target-specific causal physiology.
- **Target–drug:** direct nifedipine binding at the Cav1.1 DHP pocket and strong structural convergence at the identical Cav1.2 pocket; missing direct human Cav1.2 binding/functional inhibition, state dependence and matched tissue potency. Best label: direct measurement (Cav1.1) + independent structural convergence/prediction (Cav1.2), with functional state/tissue selectivity unresolved.

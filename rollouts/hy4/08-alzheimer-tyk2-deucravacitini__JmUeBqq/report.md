# Establishing the TYK2–TDP-43-positive AD–deucravacitinib chain from primary data

## Bottom line and evidence grade

This proposition is **preprint-grade and has a lower evidence grade than classical genetic tasks**. I did not use the backing publication, its abstract/DOI, or any precomputed mechanism/answer source to reach the conclusion. GEO/PRIDE/RCSB/PubChem/UniProt records were used as raw measurements, coordinate files, and design metadata only; PRIDE project prose and GEO series summaries were not used as evidence for a link.

- **Link 1 (disease → target): weak, non-specific association; not established.** The best available human TDP-43 pathology contrast shows a nominal `OAS3` increase but no pathway-specific, multiple-testing-robust activation. AD case/control and Tardbp-containing mouse ADRD data converge negatively. No causal or direct TYK2-activity measurement exists in TDP-43-positive AD brain among the executed data.
- **Link 2 (target → drug): direct structural measurement of a close analog's TYK2-JH2 binding, plus perturbation with controls; molecular selectivity remains a prediction.** A 2.35 Å X-ray structure places the isotope-insensitively identical non-deuterated analog in TYK2 JH2. A neural-cell TMT perturbation shows that `TYK2-IN-4` suppresses polyIC-induced interferon-stimulated proteins, but so does baricitinib, and no kinome-wide binding/activity measurement was produced.
- **Whole chain: not established.** The strongest drug evidence is off-disease and molecularly indirect for the exact deuterated molecule; the strongest disease evidence is a weak association. I did not promote docking to binding, sequence alignment to measured selectivity, or correlation to cause.

## Data and processing

| Source | Raw/near-raw input | Processing and controls | Output |
|---|---|---|---|
| GEO `GSE352490` | 24 anterior-hippocampus Xenium `cell_feature_matrix.h5` and `cell_metadata.csv.gz` pairs; 541 features, 378 ordinary genes; 499,356 QC-pass cells, 11,619,062 panel counts | Donor pseudobulk CPM/log2CPM; LATE-NC stage 0 vs 2/3; OLS with age, sex, slide-block fixed effects, HC3 SE; BH FDR; 10,000 expression-matched random 6-gene sets; cell-type-stratified pseudobulk; microglia-fraction sensitivity | `analysis/logs/build_gse352490_pseudobulk.log`, `analysis/logs/main_stats.log`, `analysis/tables/gse352490_gene_tests.csv` |
| GEO `GSE146102`/`GSE146103`/`GSE146104` | Raw normalized AEC and neutrophil count matrices, WT vs Tyk2-KO, mock/IFNαβ/IFNλ | Derived a 50-gene TYK2-dependent type-I-IFN signature and a 50-gene IFNλ-preserved/shared ISG control; OLS genotype×IFN interaction; cross-cell-type validation | `analysis/logs/derive_ifn_signature.log`, `analysis/tables/tyk2_dependent_IFN_signature.csv`, `analysis/tables/IFNL_preserved_shared_ISG_signature.csv` |
| GEO `GSE293440` | 290-sample, 56,748-gene mouse ADRD knock-in cortex FPKM matrix + sample characteristics | Covariate-adjusted matched `APP-PSEN1-Mapt` vs `APP-PSEN1-Mapt-Tardbp` pair, broad AD-KI model with base-genotype effects, 5,000 expression-matched random 50-gene sets, BH gene-level tests | `analysis/logs/main_stats.log`, `analysis/tables/gse293440_signature_gene_tests.csv` |
| GEO `GSE84422` | GPL570 RMA matrix, 102 samples, 62 subjects, 74 AD/28 normal, 2 regions; 50 selected IFN-pathway probes / 46 measured / 33 genes | Probe-to-gene averaging, z-scoring, OLS adjusted for age, sex, race, PMI, pH, region, subject-clustered SE; BH; 2,000 expression-matched random sets | `analysis/logs/gse84422_ifn.log`, `analysis/tables/gse84422_IFN_gene_tests.csv` |
| GEO `GSE212682` | 321 sample metadata records | TDP-43 stage × AD-severity crosstab, to assess confounding only (no expression endpoint) | `analysis/logs/gse212682_confounding.log` |
| PubChem, RCSB PDB, UniProt | CID property/synonym JSON, `6NZP.pdb`, `P29597` feature table | RDKit canonicalization/Morgan similarity; PDB contact geometry; UniProt domain boundaries; JAK-family JH2 alignment | `analysis/logs/drug_identity.log`, `analysis/logs/rcsb_search.log`, `analysis/logs/structure_6nzp.log`, `analysis/logs/jh2_selectivity.log`, `analysis/logs/P29597_uniprot.txt` |
| PRIDE `PXD043641`, fraction 1 | 700 MB Thermo `.raw`, 61 MB `.mzIdentML`, channel legend | ThermoRawFileParser MS2/MS3 mzML conversion; confident rank-1 PSM→gene map; MS3 precursor linkage; 10 described TMTpro reporter masses; loading normalization; gene-level median log2 channels; Mann–Whitney and expression-matched random protein sets; exploratory channel-level Welch/BH tests | `analysis/logs/trfp_fr1_mzml.log`, `analysis/logs/pride_fr1_tmt.log`, `analysis/tables/pride_fr1_*` |

Primary scripts are in `/app/analysis/`; raw inputs are under `/app/data/raw/`. All numbers below come from those executed scripts and their saved logs/tables.

## Link 1: is type-I IFN/TYK2 specifically activated in TDP-43-pathology-positive AD brain?

**Strength: weak association; negative independent convergence; genetic perturbation with controls only in a surrogate cell system. No causal or direct measurement in the diseased human brain.**

### Justified controls and the pathology contrast

The human cohort most directly justified by public metadata is `GSE352490`: 12 LATE-NC stage 0 donors versus 6 stage 2 and 6 stage 3 donors, balanced across 6 slide blocks; age and sex were available and adjusted. The stage 2/3 group has extensive phosphorylated TDP-43 pathology; stage 0 is the justified TDP-43-negative control. A `CE_STMN2` cryptic-exon positive control trended upward (mean log2CPM 7.497 vs 7.997; one-sided Mann–Whitney p=0.0630; adjusted OLS beta=0.4047, p=0.0896), supporting the pathology grouping but not reaching significance.

**Important design gap:** the sample characteristics contain LATE stage, age, sex and slide block, but no Braak/Thal/CERAD/AD-neuropathology score. The series title invokes Alzheimer's disease, but this is not a verified AD-pathology-positive versus AD-pathology-negative contrast. `GSE84422` is an AD case/control cohort but has no TDP-43 annotation. Thus no single executed dataset cleanly identifies “TDP-43-pathology-positive AD brain” with its required control. A methylation metadata crosstab (`GSE212682`) shows why this matters: AD severity 0/1 had only TDP-43 stage 0 (16 and 16 samples), whereas severity 3 included 109 stage 0, 6 stage 1, 75 stage 2 and 5 stage 3; TDP-43 stage and AD severity are confounded.

### Evidence for activation

Among six panel-accessible IFN/pathway genes, `OAS3` had the clearest nominal increase: adjusted beta=0.769, p=0.0232; one-sided Mann–Whitney p=0.00305; mean log2CPM 7.171 vs 7.995. `STAT3` showed beta=0.399, p=0.0856 (Mann–Whitney p=0.0202), and `IFITM3` beta=0.323, p=0.315 (Mann–Whitney p=0.0786). `B2M`, `TBK1`, and `TRAF3` were null or inconsistent (beta=0.253, 0.095, -0.046; p=0.312, 0.640, 0.758).

Cell-type-stratified scores gave nominal excitatory-neuron and astrocyte signals (ExcN beta=0.733, p=0.0298; Astro beta=0.517, p=0.0449), but BH q=0.180 for both; microglia/macrophage/T cells were negative (beta=-0.133, p=0.604). No cell-type q was <0.05.

### Evidence against specificity

- Gene-wide BH on 378 ordinary genes yielded 5 FDR<0.05 genes (`SOD1`, `GRN`, `APOC1`, `CDH4`, `ABCA1`), none an IFN/TYK2-pathway gene. `OAS3` had q=0.1685.
- The 6-gene IFN score gave beta=0.530, p=0.129; 10,000 expression-matched random 6-gene sets gave empirical two-sided p=0.2454 (observed t=2.025, random 95% |t|=3.196). Adding microglia fraction gave beta=0.509, p=0.183.
- Only one gene from the empirically derived 50-gene TYK2-dependent IFN signature (`OAS3`/`Oas3`) is present on the Xenium panel; the control signature had no overlap. Therefore this cohort cannot test pathway specificity with an unbiased IFN program.
- `GSE84422` AD versus normal, covariate- and subject-cluster-adjusted, gave empirical-signature score beta=-0.505, p=0.347 (19 human-homolog genes), core IFN score beta=-0.388, p=0.455 (26 genes), no gene with FDR<0.05, and random-set p=0.095. This is an AD case/control association, not TDP-43-specific, but it provides a negative control against a general AD IFN activation.
- `GSE293440` matched mouse ADRD pair (`APP-PSEN1-Mapt` n=38 vs `APP-PSEN1-Mapt-Tardbp` n=35): TYK2-dependent 50-ISG score beta=0.0358, p=0.612; shared ISG score beta=-0.0283, p=0.605; `Tyk2` mRNA beta=-0.0228, p=0.565. Broad AD-KI with base-genotype effects gave beta=0.0365, p=0.582; expression-matched random 50-gene sets p=0.562; 28/50 signature genes had positive beta, 1 nominal p<0.05, 0 FDR<0.05. This is **independent negative convergence** in a Tardbp-containing ADRD model, albeit not a direct human pTDP-43 pathology model.

### Biological plausibility from a genuine perturbation

`GSE146102`/`GSE146103`/`GSE146104` raw counts provide **perturbation with genetic controls**, but in mouse airway epithelial cells and neutrophils, not AD brain:

- AEC, derived 50-gene score: WT IFNαβ effect 1.788, p=0.000181; Tyk2-KO effect 0.697, p=0.0374; genotype×IFN interaction beta=-1.091, p=0.0419.
- IFNλ response was preserved in AEC (WT 1.989, p=0.00232; KO 2.114, p=6.21e-6), giving pathway specificity for the genetic perturbation.
- Neutrophils did not reproduce TYK2 dependence: WT IFNαβ 2.352, p=0.000615; KO 2.398, p=9.71e-10; interaction beta=0.0456, p=0.655.

Thus TYK2 can be genetically required for a type-I IFN transcriptional program in one cell type, but that program is context-dependent. This supports target/pathway plausibility and gives a preregistered-like signature for the negative tests above; it does not establish activation or causality in TDP-43-positive AD brain.

**Link 1 verdict.** A weak, single-gene association (`OAS3`) survives neither panel-wide FDR nor expression-matched random-set control; the IFN score is null; AD and mouse ADRD controls are negative; there is no direct pTYK2/pSTAT1/kinase-activity measurement in the relevant human cells. I therefore call Link 1 **weak association**, with **negative independent convergence** and only **surrogate-system perturbation with controls**. It stays weak.

## Link 2: does deucravacitinib directly and selectively engage TYK2?

**Strength: direct crystallographic measurement of a close analog's binding; chemical-identity convergence; functional perturbation with controls; selectivity as a structural prediction.** Exact-drug binding and measured kinome-wide selectivity are missing.

### Identity and direct structural measurement

- PubChem CID `134821691` has formula `C20H22N8O3`, connectivity SMILES `CNC(=O)C1=NN=C(C=C1NC2=CC=CC(=C2OC)C3=NN(C=N3)C)NC(=O)C4CC4`, InChIKey `BZZKEPGENYLQSC-FIBGUPNXSA-N`, and synonyms including `Deucravacitinib`, `BMS-986165`, `Sotyktu`, and `Tyk2-IN-4` (`analysis/logs/drug_identity.log`).
- Non-deuterated CID `138713709` has the same connectivity SMILES and `BZZKEPGENYLQSC-UHFFFAOYSA-N`, with synonyms `Deucravacitinib (non-labeled)`, `CRAVACITINIB`, and `Tyk2-IN-4(BMS986165)`.
- RCSB full-text search for `BMS-986165` returned `6NZP`, `6NZQ`, `6NZR`; `6NZP` is a 2.35 Å X-ray structure whose PDB `COMPND` says TYK2 pseudokinase domain residues 575–869, UniProt `P29597`. Its ligand `LB7` has the same non-deuterated InChIKey; RDKit isotope-insensitive canonical SMILES are identical and Morgan Tanimoto similarity to deucravacitinib is 1.0. PubChem InChI confirms the drug's `/i1D3` trideuteromethyl layer and the analog's unlabelled layer (`analysis/logs/structure_6nzp.log`).
- Direct coordinate measurement: 21 protein residues within 4 Å in chain A and 22 in chain B. Putative ≤3.5 Å donor–acceptor pairs include `O1–Lys642 NZ` 2.88/2.67 Å, `N3–Val690 O` 2.94/2.87 Å, `N2–Val690 N` 2.93/3.03 Å, `N5–Glu688 O` 2.98/3.07 Å, `N6–Arg738 NH2` 3.07/3.13 Å, `N7–Gln597 O` 3.27/3.19 Å, and `O1–Ser758 OG` 3.15/3.32 Å. UniProt annotates TYK2 `Protein kinase 1` 589–875 and `Protein kinase 2` 897–1176; the co-crystal ligand sits in the JH2/pseudokinase region, not the ATP site of the active kinase-2 domain.

This is a **direct measurement** of an experimental binding mode for the non-deuterated analog, plus **independent convergence** of PubChem identity and crystallographic chemistry. It is not a co-structure of the exact trideuteromethyl drug, and no affinity/kinetic constant was measured by my commands. No docking was used.

### Selectivity: prediction, not measurement

`analysis/logs/jh2_selectivity.log` aligned the TYK2 JH2 contact residues to JAK1/JAK2/JAK3 pseudokinase domains: contact identity was JAK1 13/21 (0.619), JAK2 12/21 (0.571), JAK3 11/21 (0.524). Polar contacts are mostly conserved (`Lys642`, `Glu688`, `Val690`, `Ser758` are identical in all three; `Arg738` is Lys/Lys/Arg). Divergence at some nonpolar contacts makes an allosteric-JH2 selectivity mechanism plausible, but sequence-alignment similarity is a **prediction** only; it does not establish differential affinity, occupancy, or kinome selectivity.

### Functional perturbation with controls

PRIDE `PXD043641` fraction 1 provides a **perturbation with controls** in ReN VM human neural cells. The channel legend assigns 3 DMSO+lipofectamine controls (`126`, `127n`, `127c`), 3 DMSO+PIC (`128n`, `128c`, `129n`), 2 baricitinib+PIC (`129c`, `130n`) and 2 `TYK2-IN-4`+PIC (`130c`, `131`), all 24 h; drugs at 10 µM and 8 µg/ml HMW polyIC in the sample/remarks fields. PubChem synonyms connect `TYK2-IN-4` to deucravacitinib/BMS-986165. The `remarks` column says polyIC transfection for all ten rows, including the lipofectamine-labelled controls, so the control annotation is somewhat ambiguous; the sample names were used as the group definition.

Processing: 35,362 spectrum identification results, 14,727 rank-1 `passThreshold=true` items, 14,580 unambiguous PSMs (3,615 genes); 36,269 MS3 spectra; 14,580 linked to confident PSMs; 14,508 gave all 10 described reporter ions (3,609 genes). MS3 precursor refs linked each quantification scan back to its MS2 identification scan. Ten channel totals were normalized to their grand mean (loading factors 0.875–1.106); gene-level log2 channel values were PSM medians. Median PSM/gene=2, max=113, 2,345 genes with ≥2 PSMs.

The 11 uppercase homologs of the TYK2-dependent 50-ISG signature detected were `DDX60`, `GBP3`, `HERC6`, `IFIT1`, `IFIT2`, `IFIT3`, `ISG15`, `MX1`, `OAS3`, `STAT1`, `STAT2`; the shared/IFNλ-preserved control set had 10 detected proteins.

| Contrast | Mean of 11 ISGs | All-gene median | Mann–Whitney p (ISGs vs rest) | Expression-matched random-set p |
|---|---:|---:|---:|---:|
| PIC − lipofectamine control | +1.996 | -0.0453 | 2.36e-8 | 0/2000 as high |
| TYK2-IN-4 − DMSO+PIC | -1.362 | -0.0056 | 2.73e-8 | 0/2000 as low |
| Baricitinib − DMSO+PIC | -1.693 | +0.0412 | 2.32e-8 | 0/2000 as low |
| TYK2-IN-4 − baricitinib | +0.331 | -0.0452 | 0.00773 | 1.0 for a stronger suppressive effect |

The positive control is strong: polyIC induced the ISG protein set, and both inhibitors reversed it. Individual ISG reductions by TYK2-IN-4 ranged from -0.633 (`IFIT2`) to -2.284 (`IFIT1`); baricitinib ranged from -0.517 (`IFIT2`) to -3.054 (`ISG15`). The shared/IFNλ-preserved ISG set was induced +2.258 and suppressed -1.853 by TYK2-IN-4 and -2.006 by baricitinib, so the response was **not specific to the TYK2-dependent signature**. TYK2-IN-4 was slightly less suppressive than baricitinib on the 11 ISGs (+0.331 log2), with no random-set support for superior suppression. Exploratory channel-level Welch tests found 0 FDR<0.05 genes for either drug-vs-PIC contrast (versus 29 for induction), reflecting only 2–3 channels per group; gene-set effects, not single-protein FDR, carry this result.

Additional limitations: only 1 of 24 fractions was quantified; the kit was TMTpro 16plex and six reporter channels present in MS3 were not described by the legend and were excluded; no isotopic-impurity correction or isolation-specificity filtering was reproduced; TMT channels may include pseudoreplication. PRIDE protocol metadata says relative quantification required summed MS3 signal/noise >200 and isolation specificity >70%; my reanalysis did not reproduce those exact filters.

**Link 2 verdict.** Deucravacitinib's chemical identity converges on an experimental TYK2-JH2 co-crystal of its isotope-insensitively identical non-deuterated analog: **direct measurement plus independent convergence** for the binding site. In neural cells, a deucravacitinib-synonym drug attenuates a polyIC-induced IFN protein program with DMSO, lipofectamine, baricitinib and random-protein controls: **perturbation with controls**, but not direct target engagement or selectivity. Selectivity is supported only by **structural prediction** and a non-discriminating functional comparison. The exact deuterated drug's binding thermodynamics and a kinome-wide selectivity measurement are absent.

## Missing observations and what would reach the next grade

1. **Direct disease-target measurement.** Need pTYK2/pSTAT1 or TYK2 kinase activity, plus an unbiased transcriptome/proteome, measured in the same AD brain cohort with joint TDP-43 pathology stage and Braak/Thal/CERAD annotation; compare TDP-43-positive AD, TDP-43-negative AD matched on AD severity, and non-AD controls, with age, sex, PMI, region/batch and cell composition controlled. The current Xenium panel has only `OAS3` from the 50-gene empirical signature and has no AD-neuropathology covariates.
2. **Causal disease-target evidence.** Need patient-derived TDP-43-pathology neural cultures/organoids with TYK2 knockout, JH2-site mutant rescue, and deucravacitinib plus inactive analog; or human genetic evidence linking TYK2 variation to the TDP-43-positive AD IFN endophenotype. The mouse airway Tyk2-KO perturbation is not a disease-brain perturbation, and the Tardbp ADRD model was negative.
3. **Exact-drug direct engagement.** Need a co-crystal/cryo-EM structure of trideuteromethyl deucravacitinib with TYK2 JH2, and SPR/ITC or another direct Kd/koff measurement. A Morgan similarity of 1.0 and an analog co-structure are strong identity/pose convergence, not an exact-drug affinity measurement.
4. **Measured selectivity.** Need kinome-wide competitive binding or enzymatic activity data for deucravacitinib versus JAK1/JAK2/JAK3 and a broad kinase panel, plus cellular target engagement (chemical proteomics/CETSA/nanoBRET) lost in TYK2-KO or JH2-binding-site-mutant cells. JAK-family alignment identities of 0.524–0.619 and the baricitinib comparison do not measure selectivity; both drugs suppressed the same ISG and shared-ISG proteins.
5. **Complete proteomic replication.** All 24 PRIDE fractions with isotopic-impurity correction, original isolation-specificity/SN filters, unambiguous labels for all 16 channels, and independent biological replicates would be needed to turn the fraction-1 functional signal into a proteome-wide, reproducible drug-response result.

## Conclusion

The public primary data support two very different levels of evidence. For **Link 1**, there is a weak, non-specific association centered on `OAS3`, a negative AD case/control result, negative convergence from Tardbp-containing mouse ADRD cortex, and a strong but context-specific genetic perturbation in mouse airway cells. There is no direct or causal observation of TYK2 pathway activation in TDP-43-positive AD brain. For **Link 2**, there is an experimental co-crystal of a chemically equivalent non-deuterated analog in the TYK2 JH2 allosteric domain and a controlled neural-cell perturbation showing attenuation of polyIC-induced ISG proteins; selectivity remains a structural prediction and a functional response indistinguishable from broad JAK inhibition. The full triplet is therefore **not established** from these data; this is a lower-grade, preprint-level proposition whose disease-target link stays weak and whose target-drug selectivity is not directly measured.

**Reproducibility:** key executed outputs are `analysis/logs/main_stats.log`, `analysis/logs/derive_ifn_signature.log`, `analysis/logs/gse84422_ifn.log`, `analysis/logs/gse212682_confounding.log`, `analysis/logs/drug_identity.log`, `analysis/logs/rcsb_search.log`, `analysis/logs/structure_6nzp.log`, `analysis/logs/jh2_selectivity.log`, `analysis/logs/pride_fr1_tmt.log`, `analysis/logs/tmt_channel_audit.log`, `analysis/logs/report_key_checks.log`, and the tables in `analysis/tables/`.

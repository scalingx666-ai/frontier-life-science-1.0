# BCR–ABL1 in chronic-phase CML and imatinib engagement: evidence rebuilt from raw data

## Scope and source discipline

I treated the disease→target link, the target→drug link, and the fusion-selectivity subclaim as three separate questions. Numerical claims below come from commands whose scripts and stdout are in `/app/analysis/`; downloaded inputs are in `/app/data/`. I used public raw/near-raw measurements: sequence reads and sample metadata, fusion/dependency calls with their read counts, raw plate-level dose-response intensities, X-ray coordinates and structure factors, and a kinome competition-binding matrix. I used PDB/PubChem/Ensembl identities and GEO/ENA/SRA/CCLE/GDSC/DepMap metadata to label samples, not as statements of the conclusion. I did not use Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL target/mechanism/activity queries, BindingDB, PubMed/Europe PMC, Wikipedia, or a chat answer. PubChem BioAssay records deposited from ChEMBL were inspected during orientation but **excluded from all conclusions**; the only PubChem BioAssay used as evidence is Ambit Biosciences AID 1433, a raw 317-construct binding panel.

## Data and processing

| Input | Processing and controls |
|---|---|
| GEO `GSE140385` / ENA `PRJNA589556` (4 normal bone-marrow CD34+ and 3 chronic-phase CML peripheral-blood CD34+ RNA-seq samples; `GSE140385_family.soft`, `PRJNA589556_runs.tsv`) | Parsed SOFT labels and run metadata; fetched base-called spots through the SRA run API; searched both strands for exact 20-mers spanning BCR exon 13/exon 14→ABL1 exon 2 fusions. |
| GRCh37 Ensembl REST exon coordinates/sequences, `NM_004327.4`, `NM_005157.6`, fusion-transcript sequence records, and `PRJNA1446216` Sanger transcript reads | Reconstructed e13a2/e14a2 junctions from exon ends `22:23631808`/`22:23632600` and ABL1 exon-2 start `9:133729451`; required ≥8 ABL1-side bases in a junction 20-mer and removed k-mers present in normal BCR/ABL1 transcripts; queried both orientations. |
| Broad CCLE `CCLE_Fusions_20181130.txt`, `Cell_lines_annotations_20181226.txt`, `CCLE_translocations_SvABA_20181221.xlsx` | Selected BCR→ABL1 calls, kept one strongest call per cell line, required ≥50 junction and ≥20 spanning fragments, checked `ONLY_REF_SPLICE`/large-anchor support, annotated lineage, and checked an orthogonal DNA translocation call. |
| Sanger Project Score2 combined Sanger-v2/Broad-21Q2 CRISPR fold-change scores | Parsed the four metadata rows and 17,645 gene rows; compared 7 high-confidence fusion-positive lines with 1,100 others by one-sided Mann–Whitney; used ribosomal essential genes and EGFR as gene-level controls and ranked all genes by differential depletion. |
| GDSC1 raw well intensities, fitted-dose-response workbook, Sanger fusion calls, screened-compound identity table | Subtracted per-plate `B` blank, normalized to per-plate `NC-0` control, formed median concentration-response curves, computed empirical log-concentration AUC, interpolated IC50 and fit a 4-parameter logistic. Compared 10 fusion-positive with 394 other lines; erlotinib and doxorubicin were drug-specificity controls. |
| RCSB PDB `1IEP`, `2HYY`, `1M52`, `1FPU`, `3CS9`, `2G1T`; CCD `STI`; `1IEP-sf.cif`; `1iep_validation.xml.gz`; PubChem CID 5291 SDF/properties | Matched ligand identity by InChIKey/canonical SMILES; enumerated protein–ligand contacts; Kabsch-aligned kinase cores and computed DFG torsions/salt-bridge distances; computed an omit difference map from raw Fobs and model-calculated phases, with full-model and shifted-atom-cloud controls. |
| PubChem BioAssay `AID 1433` (Ambit), plus the PDF supplementary Tables 2/4 of the same 38-inhibitor × 317-construct binding panel | Read raw Kd/panel names from the AID CSV, reconstructed the full Kd matrix from PDF tables with `pdfplumber`, classified 27 allelic-mutant constructs versus 290 wild-type/domain constructs, and recomputed selectivity fractions and ranks. PDF and AID values agreed (maximum difference 0 nM on name-matched rows). |

All fusion k-mer scans, plate normalizations, structural fits, and selectivity calculations are reproducible from `/app/analysis/*.py`; stdout files `*_output.txt` and `sra_fusion_scan3_10M.txt` contain the numbers quoted here.

## Link 1: chronic-phase CML → BCR–ABL1 as a kinase-dependent driver

### Direct sequence/archival evidence

GEO SOFT metadata explicitly distinguishes four normal bone-marrow CD34+ samples from three `origin: Chronic phase CML patient peripheral blood` CD34+ samples (`/app/analysis/GSE140385_family.soft`). To avoid turning the label into a conclusion, I attempted independent fusion-read detection. Ensembl GRCh37 exon coordinates identify BCR exon-rank-13 end `22:23631808`, exon-rank-14 end `22:23632600`, and ABL1 exon-2 start `9:133729451`; these match the two BCR and the ABL1 breakpoints in CCLE fusion calls. In 32 blood-derived, transcriptomic, bidirectional Sanger reads from `PRJNA1446216`, **32/32 contained at least one isoform-specific e13a2 or e14a2 junction 20-mer** (`sanger_fusion_reads_output.txt`). The reads are 248–370 bases and visibly extend from BCR sequence into ABL1 exon-2/kinase-coding sequence.

In CCLE RNA-seq, there were 32 BCR–ABL1 calls over 17 lines. Using the strongest call per line, 16 lines had ≥50 junction and ≥20 spanning fragments; **14 were annotated CML**, one was B-cell ALL (`SUP-B15`), one AML, and the remaining weak call was an ovarian line with 1 junction/2 spanning fragments and no large-anchor support (`ccle_fusion_summary_output.txt`). Strong CML calls had 74–307 junction and 46–302 spanning fragments, all `ONLY_REF_SPLICE` with `YES` large-anchor support. The independent SvABA DNA table contains an in-frame `BCR,ABL1` translocation in `LAMA84` at `22:23634353` / `9:133687005`, marked `cosmic_fus=True`. Thus transcript junctions, genomic rearrangement, and annotated CML lineage converge, while a low-support ovarian call shows why read-count thresholds matter.

A negative result is important: in `GSE140385` I scanned the first **10,000,000 spots** of the CP3 run `SRR10446450` and the first **10,000,000 spots** of normal BM1 `SRR10446444` for the same both-orientation e13a2/e14a2 20-mer set: **0 and 0 junction-positive spots** (`sra_fusion_scan3_10M.txt`). With 2×106-base reads, 10M spots is ~2.1 Gb of sequence per run, still only ~8% of each run. This is neither evidence that the fusion is absent nor proof that it is present; low transcript abundance, treatment status, library design, Sanger/RNA-seq sampling, and the incomplete scan can all explain it. **The missing observation is direct fusion-junction or breakpoint reads from these exact untreated CP-CML CD34+ aliquots, with lineage/clonality and depth documented.** I therefore do not claim direct patient-fusion detection from this cohort.

### Perturbation with controls

From Project Score2 CRISPR fold changes (negative = depletion), 7 fusion-positive CML lines were available among 1,107 screened models. `ABL1` was the **most selectively depleted gene** and `BCR` the second:

| Gene | mean fusion+ | mean other 1,100 lines | one-sided MWU p | fusion-line rank within each line |
|---|---:|---:|---:|---|
| ABL1 | −2.613 | +0.240 | 2.54×10⁻⁶ | 1st–9th of 1,107 |
| BCR | −2.104 | +0.283 | 2.49×10⁻⁶ | — |
| RPL23 (essential control) | −2.457 | −2.890 | 0.991 (not selective) | — |
| EGFR (non-dependency control) | +0.314 | −0.078 | 0.939 | — |

The next selective genes (`SOS1`, `MYB`, `GAB2`, `LDB1`, `STAT5B`, `GRB2`) are consistent with a fusion-driven signalling network, but the top two are the fusion's own partner genes. This is genetic perturbation with hundreds of internal controls, not merely correlation.

For pharmacological/kinase-activity perturbation I refit GDSC1 raw intensities for imatinib (`DRUG_ID 34`, 9 concentrations 0.0078125–2 µM). InChIKey `KTUFNOKKBVMGRW-UHFFFAOYSA-N` ties GDSC's imatinib to PubChem CID 5291 and PDB ligand `STI`. Among 404 lines, imatinib was far more active against the 10 measurable BCR→ABL1 in-frame lines:

| Measurement | Fusion+ (n=10) | Others (n=394) |
|---|---:|---:|
| median raw AUC (lower = more inhibition) | 0.560 | 0.980 |
| one-sided MWU p (fusion+ vs others) | 3.44×10⁻⁷ | — |
| median minimum viability | 0.199 | 0.897 |
| fraction with interpolated IC50 ≤ 2 µM | 0.90 | 0.02 |
| median 4-parameter-logistic IC50 | 0.116 µM | 0.987 µM |

Specific fusion-line 4PL IC50s ranged 0.019–0.186 µM for nine lines (e.g. LAMA-84 0.074 µM, K-562 0.182 µM); `KU812` was an outlier with raw AUC 0.965 and fitted IC50 4.17 µM. Two specificity controls reject general chemosensitivity of fusion-positive lines: erlotinib AUC medians 0.992 vs 0.981 (p=0.891), and doxorubicin 0.685 vs 0.626 (p=0.521). Erlotinib gave no fusion-line IC50 ≤2 µM; doxorubicin inhibited essentially all lines. A nonfusion line, `ALL-SIL`, was imatinib-sensitive (AUC 0.26), showing that cellular response is not a perfect fusion classifier and can reflect annotation gaps or other targets.

Because imatinib's direct measured target is the ABL kinase domain (see Link 2), the convergent loss of fitness after `ABL1`/`BCR` knockout and the selective, drug-controlled loss of viability after ABL-kinase inhibition support **dependence on the fusion's kinase activity**, not just the presence of a transcript.

**Strength: independent convergence of direct sequence/structural-variant measurements and perturbation with controls.** Evidence against/limits: BCR–ABL1 is not CML-exclusive (`SUP-B15` Ph+ ALL), most CML cell models are blast-phase rather than chronic-phase, `KU812` and `ALL-SIL` show biological heterogeneity, and GSE140385 does not yield a positive junction-read observation in the scanned subset. A clean **causal** demonstration in a primary chronic-phase clone—longitudinal acquisition of the fusion followed by clonal expansion, and selective elimination of that clone by kinase inhibition with an isogenic drug-resistant rescue—is not present in the raw datasets I analyzed. That is the named missing causal observation.

## Link 2: imatinib → direct engagement of the ABL kinase domain

### Chemical identity and crystallographic measurement

RCSB CCD `STI` and PubChem CID 5291 both have formula C29H31N7O, InChIKey `KTUFNOKKBVMGRW-UHFFFAOYSA-N`, and identical RDKit-canonical SMILES; the CCD weight is 493.603 and PubChem's SDF-derived MW 493.615 (`structure_analysis_output.txt`). PDB `1IEP` contains two copies of `STI` in the isolated c-Abl kinase domain (mouse ABL1 P00520; X-ray, 2.1 Å, Rwork/Rfree 0.231/0.262). Chain A's 37 ligand heavy atoms make **115 contacts ≤4 Å** with 2,229 protein heavy atoms. Polar contacts ≤3.5 Å include `N13–THR315:OG1` 2.88 Å, `N3–MET318:N` 2.90 Å, `O29–ASP381:N` 2.90 Å, `N21–GLU286:OE2` 3.00 Å, and `N51–ILE360:O` 2.67 Å. These are measured coordinates, not docking predictions.

Raw-diffraction support is also direct. The RCSB density-fit report gives chain A/B `STI` RSCC 0.950/0.926, RSR 0.073/0.085, occupancy 1.000, 37 EDS atoms (`/app/analysis/1IEP_validation.xml`). Independently, I computed `Fobs − k(s)|Fc_omit|` maps from `1IEP-sf.cif` with all `STI` atoms omitted, shell-scaled model amplitudes and Fc phases; grid σ was 0.0144. The ligand atom clouds averaged **+1.62σ (chain A) and +1.34σ (chain B)** above the omit map; 27%/16% of ligand atoms exceeded +2σ, versus 0.5% of random unit-cell points. **0/1000** translated atom-cloud controls reached the observed chain-A mean. Restoring `STI` to the model reduced the same ligand-site means to **−1.10σ/−0.63σ**. This is an experimental omit-density control, not a score from a docking program.

### Bound conformation: direct structural measurement

I aligned kinase Cα cores (residues 245–380 and 391–490) of `1IEP`, `2HYY`, `1FPU`, `3CS9`, and `2G1T` to active-like `1M52` (DFG-in reference; `P17` ligand). Coordinate-derived torsion/salt-bridge values:

| Structure | ligand | Asp381 ψ | Phe382 χ1 | Asp381 carboxylate displacement from 1M52 | Lys271–Glu286 |
|---|---|---:|---:|---:|---:|
| 1M52 A | P17 | −13.8° | +62.0° | 0.00 Å | 2.71 Å |
| 1IEP A | STI | +97.6° | −51.2° | 8.59 Å | 3.10 Å |
| 2HYY A | STI | +107.7° | −52.1° | 8.50 Å | 3.00 Å |
| 3CS9 A | nilotinib | +95.7° | −51.3° | 8.72 Å | 2.96 Å |
| 2G1T A | `112` | +38.8° | +38.5° | 7.07 Å | 14.45 Å |

The imatinib-bound copies in both `1IEP` and all four chains of `2HYY` share the same flipped DFG geometry: Asp381 ψ ~+98–108°, Phe382 χ1 ~−51°, an ~8.5–8.8 Å relocation of the Asp381 carboxylate versus DFG-in, and an intact ~3.0 Å Lys271–Glu286 salt bridge. This is **DFG-out / inactive activation-loop conformation with αC-in**, distinct from the `2G1T` Src-like inactive state (αC-out, 14.45 Å salt bridge). The imatinib amide carbonyl contacts the DFG Asp381 backbone, and its anilino NH contacts gatekeeper Thr315; the panel below tests those contacts biochemically.

**Strength: direct measurement** for engagement and bound conformation, with independent convergence from `1IEP` (2 chains), `2HYY` (4 chains), raw density/omit controls, and a second DFG-out inhibitor. Limits: these are static crystals of an isolated kinase domain, not full-length p210 BCR–ABL1; they do not measure solution occupancy, binding kinetics, or conformational selection. A time-resolved solution/HDX/NMR measurement would be needed for those dynamic claims.

### Measured selectivity against wild-type ABL and the broader kinome

The Ambit/PubChem AID 1433 competition-binding panel measured Kd on 317 kinase constructs (290 wild-type/domain constructs plus 27 allelic mutants); blanks are censored at Kd >10 µM or non-detection in a 10 µM primary screen. For imatinib, PubChem stores **38 numerical Kd values**, 28 ≤3 µM and 16 ≤100 nM; the PDF reconstruction gives the same 38 values and reproduces the supplementary selectivity score exactly: **19/290 = 0.0655** for S(3 µM), **9/290 = 0.0310** for S(100 nM); S(1 µM)=12/290=0.0414. Using all 317 constructs, the corresponding fractions are 28/317=0.0883, 16/317=0.0505, and 20/317=0.0631. I use the 290-construct denominator for the published-style score and report both to expose the denominator effect.

The wild-type ABL1 catalytic-domain Kd is **12 nM**; it ranks only **4th** among the 38 measured constructs. The nine wild-type/domain kinases at ≤100 nM are:

| Kinase | Kd (nM) | Kd/ABL1 |
|---|---:|---:|
| DDR1 | 0.7 | 0.058 (17.1× tighter than ABL1) |
| ABL2 | 10 | 0.833 |
| ABL1 (wild type) | 12 | 1.000 |
| PDGFRB | 14 | 1.167 |
| KIT | 14 | 1.167 |
| DDR2 | 15 | 1.250 |
| CSF1R | 19 | 1.583 |
| PDGFRA | 31 | 2.583 |
| LCK | 40 | 3.333 |

Additional ≤100 nM hits are mutant constructs (`ABL1(M351T)` 8.5, `ABL1(Q252H)` 21, `ABL1(H396P)` 35, `ABL1(Y253F)` 44, `ABL1(E255K)` 77, `KIT(V559D)` 15, `KIT(V559D,V654A)` 71 nM). Weaker measured off-targets include BLK 520 nM, `KIT(D816V)` 820 nM, LYN 890 nM, GAK 1.0 µM, RAF1 1.7 µM, and BRAF(V600E) 3.3 µM. Thus imatinib is relatively narrow across this panel (compare the same table's staurosporine S(3 µM)=0.8724) but **not ABL1-exclusive**: DDR1, ABL2, KIT, PDGFRB, DDR2, and CSF1R are comparable or tighter nanomolar binders. The gatekeeper test is especially informative: `ABL1(T315I)` has no numerical Kd (censored >10 µM/primary-screen negative), whereas WT ABL1 is 12 nM, matching the 2.88 Å imatinib–Thr315 contact; other ABL1 point mutants still bind. These are direct biochemical binding measurements on the isolated ABL1 kinase domain, not cellular potencies.

**Strength: direct measurement**, with cross-validation between PubChem AID 1433 and the reconstructed PDF matrix and a structure-to-affinity gatekeeper control. Limits: 317 constructs are a representative, not complete, kinome; Kd from competition binding is not an enzymatic IC50 at physiological ATP; censored blanks cannot resolve >10 µM affinities; isolated catalytic domains lack fusion-partner/regulatory context.

## Separate verdict on the selectivity subclaim

**Claim “cellular BCR–ABL1 dependence implies greater biochemical potency of imatinib against the fusion than against wild-type ABL” is not supported.** My search of the measured 317-construct panel names found **zero** `BCR`, `BCR-ABL`, or `Bcr-Abl` entries in both PubChem AID 1433 and the PDF matrix (`selectivity_metrics_output.txt`); the ABL entries are WT `ABL1`, `ABL2`, and point mutants of ABL1. Structures `1IEP`/`2HYY` are isolated c-Abl kinase domains, and the GDSC/CRISPR results are cellular perturbations. Cellular IC50/AUC and CRISPR depletion can establish **oncogene dependence**; they cannot be promoted to **biochemical fusion selectivity**, because expression, copy number, signalling addiction, uptake, efflux, ATP concentration, and off-targets differ between assays. In the measured biochemical panel WT ABL1 is itself a 12 nM target, and several non-ABL kinases bind as tightly or more tightly.

The missing observation is a **matched, purified-protein concentration-response experiment**: full-length p210 BCR–ABL1 fusion and wild-type ABL1 kinase-domain/full-length protein in the same buffer, ATP and substrate conditions, with replicate Kd/Ki or enzymatic IC50, uncertainty estimates, and an imatinib-resistant `T315I` fusion rescue. Heterogeneous literature-derived single-point `IC50`/`Ki` values from different constructs/labs are not a substitute and were excluded. Until such data exist, the correct selectivity statement is: **imatinib directly engages wild-type ABL1 and a small, defined set of other kinases; its therapeutic selectivity in CML arises principally from cellular dependence on BCR–ABL1, not from demonstrated preferential biochemical inhibition of the fusion over WT ABL1.**

## Overall assessment

| Component | Strength achieved | Verdict |
|---|---|---|
| CP-CML → BCR–ABL1 fusion/driver | independent convergence + perturbation with controls | Strongly supported for CML models and for kinase-dependent fusion addiction; direct primary-CP-clone causality and direct fusion reads in the GSE140385 scanned subset remain missing. |
| Imatinib → ABL kinase-domain binding | causal/direct measurement | Supported by co-crystal contacts, raw-density omit map, independent PDB entries, and 12 nM WT ABL1 Kd. |
| Bound conformation | direct measurement | DFG-out/inactive-like, αC-in; reproduced in `1IEP` and `2HYY` and distinguished from DFG-in/`2G1T` states. |
| Broad kinome selectivity | direct measurement | S(3 µM)=0.0655 on 290 WT/domain constructs; narrow but multi-kinase, with DDR1/ABL2/KIT/PDGFRB/DDR2/CSF1R as nanomolar off-targets. |
| Greater biochemical potency against fusion vs WT ABL | unsupported | No fusion construct in the matched panel; cellular dependence cannot supply this measurement. |

## Main uncertainties

- The GSE140385 CP-CML library metadata is explicit, but 0/10M scanned CP3 spots and 0/10M normal spots had fusion-junction 20-mers; this prevents a patient-level direct fusion-call claim from that cohort.
- Most fusion-positive dependency/drug models derive from blast-phase CML or Ph+ ALL; extrapolating to untreated chronic-phase clones is an inference supported by convergence, not a direct CP-clone experiment.
- `KU812` imatinib resistance and `ALL-SIL` sensitivity show incomplete genotype–response coupling; off-target kinase binding can produce exceptional responses.
- Crystal structures are static, isolated kinase domains; no full-length fusion co-structure, solution binding kinetics, or patient target-occupancy measurement was available.
- The kinome panel is censored and incomplete; no matched WT-vs-fusion biochemical potency is available, so the fusion-selectivity subclaim stays weak/unsupported.

Reproducibility: scripts in `/app/analysis/` include `sanger_fusion_reads.py`, `scan_sra_fusion3.py`, `ccle_fusion_summary.py`, `crispr_fitness_analysis.py`, `gdsc_dose_response.py`, `structure_analysis.py`, `omit_map.py`, `parse_karaman.py`, and `selectivity_metrics.py`; matching `*_output.txt` files and intermediate CSV/FASTA/maps are alongside them.

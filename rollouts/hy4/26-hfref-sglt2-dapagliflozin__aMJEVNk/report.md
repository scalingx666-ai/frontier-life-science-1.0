# Independent assessment: SLC5A2 / HFrEF and dapagliflozin engagement

## Bottom line

The two links have very different evidentiary status.

- **Disease–target (`SLC5A2` → HFrEF): weak as a *causal disease-target* claim.** There is excellent direct evidence that human SGLT2 is a kidney-proximal-tubule, sodium-coupled glucose transporter and essentially absent from cardiomyocytes. There is strong randomized evidence that **dapagliflozin improves HFrEF outcomes**. But the public human-genetic data give no common-variant association at `SLC5A2` for HFrEF, provide no usable kidney-cortex cis-eQTL instrument for Mendelian randomization or colocalization, and contain no target-specific human perturbation with HFrEF outcomes. The disease-target link therefore remains a **mechanistic prediction plus an indirect, drug-level perturbation with controls**, not a causal measurement. The randomized trial is causal for the *drug regimen*, not for the proposition that the gene participates in HFrEF pathogenesis.
- **Target–drug (dapagliflozin ↔ human SGLT2): strong direct measurement.** The 2.8 Å cryo-EM structure 8HEZ contains ligand `LE6`, whose InChIKey exactly matches PubChem dapagliflozin (CID 9887712). The independent EM map places 27/28 ligand atoms above the primary contour. Residue-level contacts define the glucose/substrate pocket of an outward-open transporter. Approximately 794-fold SGLT2-over-SGLT1 selectivity is computed from compiled human pIC50 measurements, with structural convergence from the SGLT1–LX2761 complex; the numerical selectivity is approximate because the two pIC50 values are cross-assay literature compilations, not one paired dose-response experiment. No dapagliflozin-bound SGLT1 structure was found, so its residue-level interface with dapagliflozin is **not** a measured interface.
- **Complete chain:** direct engagement plus clinical efficacy make SLC5A2 inhibition a highly plausible mediator, but do **not** close the causal chain `SLC5A2 variation/function → HFrEF → dapagliflozin benefit`. The missing observation is a target-specific human perturbation (rare-LoF burden or a valid cis instrument/colocalization) tied to HFrEF and to renal Na/glucose-flux or target-occupancy mediation. No docking, predicted interface, expression correlation, or trial-outcome correlation was promoted to binding or causality.

| Assertion | Highest strength reached here | Reason it stops there |
|---|---|---|
| SLC5A2 is kidney-proximal-tubule enriched; heart expression is near zero | **Direct measurement** of RNA abundance (bulk and consensus single-cell) | RNA abundance does not prove protein function or disease causality |
| Common genetic variation at SLC5A2 associates with HFrEF | **Negative association** (well-powered local null) | Null GWAS is not proof of no causal effect; rare/functional variants and colocalization are not covered |
| SLC5A2 mechanistically participates in HFrEF | **Prediction + indirect drug perturbation**, not causal | Structural/renal mechanism and RCT lack target-specific mediation |
| Dapagliflozin improves HFrEF outcomes | **Causal for randomized drug assignment**, placebo-controlled | Small-molecule trial does not isolate the gene |
| Dapagliflozin binds human SGLT2 in a defined pocket/state | **Direct measurement** (cryo-EM density and coordinates) | Recombinant complex, not patient target occupancy |
| Selectivity against SGLT1 | **Independent convergence** of compiled affinity measurements and experimental structural comparison | No paired raw curves, no dapagliflozin–SGLT1 structure, no mutagenesis proof |
| Full disease-target-drug chain | **Inconclusive** | Disease-target causal/mediation step missing |

---

## Data used and processing rules

I used public raw or near-raw records and computed the conclusions myself. The GWAS Catalog REST API was used only to locate summary-statistics files and study metadata, not to cite a curated association conclusion. I did not use a backing-publication abstract/DOI, PubMed/Europe PMC, Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/target/activity queries, BindingDB, Wikipedia, or a chat assistant to obtain a conclusion. Structure titles and accession IDs from RCSB are used as dataset labels; the binding and conformational conclusions come from coordinates and the deposited map.

**Inputs**

| Data | Use |
|---|---|
| GTEx v8 `gene_median_tpm.gct.gz`, eight per-tissue `gene_tpm_*.gct.gz` files, and sample attributes | 54-tissue specificity; sample-level kidney/heart/intestine/liver/muscle/blood distributions |
| Human Protein Atlas `rna_single_cell_type.tsv` | 155-cell-type consensus nCPM localization (near-raw consensus, not cell-level reads) |
| GWAS Catalog-located harmonised HFrEF summary statistics `GCST90654628` and `GCST90668010`; HERMES `GCST009541` raw heart-failure summary statistics | Local SLC5A2-locus association, power and genome-wide control |
| GTEx v8 kidney-cortex `egenes` and `signif_variant_gene_pairs` files; `GTEx_Analysis_v8_eQTL_independent.tar` | cis-eQTL instrument search and diagnostic single-variant MR |
| gnomAD v4.1 constraint metrics; IMPC `genotype-phenotype-assertions-IMPC.csv.gz` | Natural LoF tolerance and animal-perturbation audit |
| ClinicalTrials.gov `NCT03036124` full results JSON | Randomized HFrEF drug-effect data, eligibility and outcome counts |
| UniProt P31639/P13866 sequences and topology; Ensembl gene coordinates; RCSB/PDBe mmCIF coordinates; EMDB `EMD-34705` map | Sequence alignment, membrane-axis definition, contact/state analysis, experimental density |
| PubChem PUG compound CID 9887712; RCSB chemical-component `LE6`; PubChem BioAssay AIDs 1346950 and 1346965 (IUPHAR-DB deposits) | Drug identity, pocket-ligand identity, compiled human SGLT1/SGLT2 pIC50 values |

**Processing**

1. GTEx GCT files were streamed; `SLC5A2`, `SLC5A1`, median TPM, tissue-specificity tau = sum(1 − x/max x)/(n − 1), sample quantiles, zero fractions and Mann–Whitney comparisons were computed in `/app/analysis/gtex_specificity.py`.
2. HPA consensus TSV was streamed for the two genes and tau across 155 cell types was computed.
3. Harmonised GWAS files were queried remotely with `pysam.TabixFile`; columns were verified against the raw `GCST90654628.tsv` header and GWAS-SSF schema. `effect_allele_frequency` is column 6 and `p_value` column 7. GRCh38 coordinates were confirmed by dbSNP/Ensembl for rs7188278. HERMES raw gzip was streamed in hg19 coordinates.
4. A noncentral-chi-square calculation gave the 80%-power odds ratio at the local median standard error and genome-wide α = 5 × 10^-8 (`/app/analysis/hfref_locus.py`).
5. GTEx kidney eGene and significant pair tables were read from a remote uncompressed tar using HTTP byte ranges (`/app/analysis/remote_tar.py`), avoiding a 1.56 GB download.
6. For structures, `gemmi` parsed mmCIF; heavy-atom distance matrices produced contacts. A membrane normal was obtained from principal axes of UniProt-annotated TM helices and oriented using short extracellular versus cytoplasmic loops (`/app/analysis/membrane_axis.py`); loops separated by about 42 Å, and the leading eigenvector explained about 0.8 of helix-axis variance. A cylindrical grid flood-fill from the ligand centroid tested extracellular and cytoplasmic connectivity (`/app/analysis/flood_channel.py`). Kabsch superpositions used sequence-matched Cα atoms.
7. EM density was interpolated at ligand, protein and 1,000 solvent-control positions >4 Å from every modeled atom (`/app/analysis/em_density.py`).
8. Sequence mapping used a global Biopython alignment; SGLT1 contact sets came from the experimentally liganded 7WMV complex, not from docking. Selectivity pIC50 values were parsed and converted to molar IC50 and fold difference in `/app/analysis/iuphar_selectivity.py`.

Scripts and captured outputs are under `/app/analysis/` and `/app/analysis/results/`; `RUN_LOG.txt` lists 13 successfully rerun scripts; four additional reproducibility scripts have their own captured outputs. Key intermediate files include `LE6_contacts_5A.json`, `ca_rmsd_all.csv`, `GCST90654628_SLC5A2_locus.tsv`, `GCST90668010_SLC5A2_locus.tsv`, `HERMES_SLC5A2_locus.tsv`, `gtex_median_selected.tsv`, `gtex_sample_level_summary.tsv`, `hpa_single_cell_selected.tsv`, and the downloaded files in `/app/analysis/data/`.

---

# Link 1: HFrEF ↔ SLC5A2 (SGLT2)

## 1.1 Tissue and cell-type specificity: direct measurement, strong for localization

`/app/analysis/results/gtex_specificity.txt` gives the following from GTEx v8 median TPM across 54 tissues.

| Measurement | SLC5A2 | SLC5A1 (paralog control) |
|---|---:|---:|
| tau | 0.9708 | 0.9654 |
| maximum median TPM | 36.005, kidney cortex | 97.908, terminal ileum |
| kidney cortex | 36.005 | 0.2085 |
| kidney medulla | 25.330 | 0.4496 |
| heart left ventricle | 0.0227 | 45.4234 |
| heart atrial appendage | 0.0401 | 24.0102 |
| small intestine terminal ileum | 0.7403 | 97.9083 |
| tissues >1 TPM | 4 | 15 |
| kidney cortex share of summed tissue medians | 39.29% | — |

The four SLC5A2 tissues above 1 TPM were kidney cortex, kidney medulla, testis and brain cerebellar hemisphere (1.074 TPM). Forty-one tissues had >0.1 TPM, so the low-level signals are not literally tissue-exclusive; they are, however, two to three orders of magnitude below kidney cortex. The reciprocal pattern of SLC5A1 is a useful paralog control: high small-intestine and heart expression with low kidney cortex.

Sample-level GCT distributions remove the concern that a median is an artifact:

- Kidney cortex (n = 85): median 36.01 TPM, IQR 11.92–94.38, 96.5% of samples >1 TPM, none zero.
- Heart left ventricle (n = 432): median 0.0227 TPM, IQR 0–0.0486, 32.2% exactly zero, 6.7% >0.1 TPM, **no sample >1 TPM**.
- Median kidney-cortex/heart-LV ratio 1586.3; Mann–Whitney U = 36,719, p = 4.41 × 10^-49.
- Liver median 0.094 TPM, skeletal muscle 0.0245, whole blood 0.1417; these are low-level and potentially ambient/mapping signals.

HPA consensus single-cell data over 155 cell types (`/app/analysis/hpa_single_cell_selected.tsv`) give SLC5A2 tau = 0.984; proximal tubule cells 143.4 nCPM, late primary spermatocytes 101.2, late spermatids 77.4, podocytes 12.1; **cardiomyocytes 0.1 nCPM**. For SLC5A1, enterocytes 1438.2 and cardiomyocytes 242.7 nCPM. This is a near-raw consensus expression matrix, not cell-level counts; low nCPM should be interpreted conservatively.

**Interpretation.** SLC5A2 is a kidney-proximal-tubule target with strong bulk and single-cell convergence. A direct cardiomyocyte SGLT2 mechanism is implausible from expression alone. Tissue specificity is an expression measurement, not evidence that the gene causes HFrEF.

## 1.2 Human genetic support: association-level null, not causal support

### HFrEF-specific GWAS

Ensembl places `SLC5A2` at GRCh38 chr16:31,483,002–31,490,860. I analyzed ±500 kb using `/app/analysis/hfref_locus.py`; results are in `/app/analysis/results/hfref_locus.txt` and per-variant TSVs.

| Study | Design from study metadata | Variants in ±500 kb | Minimum p | Bonferroni α | 80%-power OR at median SE |
|---|---|---:|---:|---:|---:|
| `GCST90654628` | Cross-ancestry HFrEF meta; 23,749 cases; 278,438 European + 201,831 East Asian participants; local variant n = 473,279 | 879 | 0.005744 (`rs150981497`) | 5.69 × 10^-5 | 1.078 (median SE 0.0119) |
| `GCST90668010` | Japanese HFrEF discovery; 4,254 cases, up to 201,831 participants; local variant n = 194,841 | 1,751 | 4.164 × 10^-5 (`rs28767806`) | 2.86 × 10^-5 | 1.254 (median SE 0.0360) |

Neither study has a genome-wide significant or locus-wide Bonferroni-significant signal. The cross-ancestry locus has only 4 nominal p < 0.05 variants versus 44 expected (binomial p = 1.27 × 10^-14), consistent with conservative/no local signal. The Japanese locus has 126 versus 87.6 expected (binomial p = 7.43 × 10^-5), an excess compatible with LD, low-frequency variants or ancestry-specific inflation, but its best p is still above the local threshold. The power calculation used χ² threshold 29.72 for α = 5 × 10^-8 and noncentrality 39.6 for 80% power; it applies to common variants near the median SE, not rare variants with much larger SE.

### Broader heart-failure control

HERMES `GCST009541` (47,309 cases, 930,014 controls; 8,281,262 SNPs) has 295 SNPs at p < 5 × 10^-8 genome-wide, global minimum p = 5.705 × 10^-20, so the study is not underpowered in general. Around SLC5A2 ±500 kb in hg19 (chr16:30,994,323–32,002,181), there are 1,800 SNPs, minimum p = 0.001215 (`rs11574640`), Bonferroni α = 2.78 × 10^-5, and no genome-wide significant SNP. Only eight SNPs lie in the gene body; their minimum p is 0.06768. The locus has 131 nominal p < 0.05 versus 90 expected, again mild local excess but no significant locus.

### eQTL, MR and colocalization audit

The GTEx v8 kidney-cortex eGene record for `ENSG00000140675.12` (`/app/analysis/results/eqtl_summary.txt`) is negative:

- 3,566 cis variants tested; q = 0.5012, permutation p = 0.5102, beta-approximated p = 0.4946.
- Top nominal variant `rs201060689`, p = 0.001458, slope 1.256 ± 0.372, MAF 0.0137, only **two minor-allele samples**, 527,050 bp from the TSS.
- The kidney-cortex significant variant-gene-pair file has 111,169 pairs but **zero** for SLC5A2; the independent-eQTL tar also has no kidney-cortex SLC5A2 independent signal.

Thus there is no valid kidney proximal-tubule cis-eQTL instrument, and I did not pretend that a formal MR or colocalization test had been performed. As a diagnostic only, a strong non-target-tissue eQTL `rs9934336` (`chr16_31484552_G_A_b38`) was used: lung eQTL β = 0.522 ± 0.0451 (F = 134.0), pancreas β = 0.566 ± 0.0740 (F = 58.6); HFrEF β = −0.0126 ± 0.0120 (p = 0.292) in `GCST90654628`, −0.0485 ± 0.0373 (p = 0.194) in `GCST90668010`. Assuming the GTEx ALT-oriented slope and harmonised effect allele A, the lung-instrument Wald estimate is −0.0241 ± 0.0231 (p = 0.296); pancreas −0.0223 ± 0.0214 (p = 0.298). This is a **null, single-instrument diagnostic in the wrong tissue**, not a causal MR estimate. No LD clumping or colocalization was performed because the public target-tissue instrument set is empty.

### Rare variation and animal perturbation

gnomAD v4.1 constraint for canonical transcript `ENST00000330498` (`/app/analysis/results/gnomad_constraint_summary.txt`): 69 observed high-confidence LoF variants versus 69.667 expected, observed/expected = 0.9904, pLI = 9.77 × 10^-24, LOEUF upper CI = 1.21 (decile 6), missense o/e = 1.065. Natural heterozygous loss of one copy is therefore population-tolerated; such humans exist. This makes a human LoF-burden experiment conceptually possible, but a constraint table contains **no HFrEF phenotype measurement**.

IMPC has a homozygous `Slc5a2<tm1a(KOMP)Wtsi>` line with four categorical MGP histopathology assertions: liver steatosis/lipid deposition in males, liver lipid deposition in females, and pancreatic hypoplasia in females. They are “Supplied as data” assertions with p = 0, not controlled continuous cardiac or renal-glucose measurements; no HFrEF/cardiac phenotype assertion appears. This is weak animal evidence for non-cardiac phenotypes and does not bridge to HFrEF.

**Genetic conclusion.** There is a well-powered negative common-variant association and an absent target-tissue eQTL instrument. Human genetic support for SLC5A2 involvement in HFrEF is **inconclusive/absent at the causal level**; a null association cannot be promoted to “no target effect” either. Missing observations: a well-powered rare-LoF burden or protein-truncating-variant analysis with HFrEF incidence/progression; kidney proximal-tubule eQTL/pQTL summary statistics with a strong instrument and HFrEF colocalization; or a genotype-stratified SGLT2-specific mediation experiment.

## 1.3 Mechanistic plausibility across organs: prediction and independent convergence, not causal proof

### Kidney and transporter chemistry

UniProt P31639 topology (14 TM helices) maps exactly to 8HEZ chain A residues 21–672 with zero numbering offset. In the experimental dapagliflozin complex:

- A bound Na⁺ ion is 2.14–2.46 Å from the carbonyl/side-chain oxygens of A73, I76, A389, S392 and S393 (the UniProt-listed binding-site positions); it is 9.95 Å from the nearest dapagliflozin atom.
- The experimental glucose/AMG and glucose-analog structures, superposed on 8HEZ, put substrate and dapagliflozin in the same cavity: 7YNJ AMG centroid separation 3.71 Å and minimum atom distance 0.30 Å; 9KKQ glucose analog 4.58 Å / 0.60 Å; 9KMN 5.28 Å / 0.51 Å (Cα RMSDs 2.02, 2.07 and 2.96 Å).
- Dapagliflozin occupies an extracellular-connected, outward-open substrate pocket (see Link 2).

This gives a concrete structural prediction: occupation of the glucose site of a Na⁺-coupled proximal-tubule transporter should reduce tubular glucose/Na⁺ reabsorption and alter downstream renal handling. Natriuresis/osmotic diuresis, tubuloglomerular feedback, volume status, erythropoiesis and systemic metabolism are plausible routes to HFrEF benefit, but **I did not measure Na⁺/glucose flux, renal hemodynamics or a mediation path in HFrEF patients**. These remain mechanistic predictions from structure plus localization.

### Heart

Bulk heart LV SLC5A2 is 0.0227 TPM and cardiomyocyte consensus is 0.1 nCPM; SLC5A1 is 45.4 TPM and 242.7 nCPM in the corresponding measurements. Dapagliflozin is ~794-fold selective for SGLT2 over SGLT1 (below), so a direct cardiac SGLT2 off-target mechanism is weak, while SGLT1 is the paralog actually present in heart. No patient cardiac target-occupancy measurement was available.

### Gut and other organs

SLC5A1 is 97.9 TPM in terminal ileum and 1438.2 nCPM in enterocytes; dapagliflozin’s ~794-fold SGLT2 selectivity makes strong intestinal SGLT1 inhibition less likely, but no gut functional assay is in the raw data used here. Testis (16.0 TPM; germ-cell 45.7–101.2 nCPM) and cerebellar signals for SLC5A2 could be genuine low-level transcription, ambient RNA or mapping/annotation effects; no HFrEF link was inferred from them.

### Separating clinical drug effect from target involvement

ClinicalTrials.gov results for `NCT03036124` (`/app/analysis/results/clinical_trial_stats.txt`) enrolled symptomatic HFrEF NYHA II–IV, LVEF ≤40%, elevated NT-proBNP, eGFR ≥30, on background standard of care, with 2,373 randomized to dapagliflozin 10 mg and 2,371 to matching placebo. The analysis was stratified by type-2-diabetes status.

| Outcome | Dapagliflozin | Placebo | Computed / registry result |
|---|---:|---:|---|
| Primary composite (CV death, HF hospitalization, urgent HF visit) | 386 | 502 | crude risk 16.27% vs 21.17%; RR 0.768 (95% CI 0.681–0.866); χ² p = 1.48 × 10^-5; ARR 4.91%, NNT 20.4; registry Cox HR 0.74 (0.65–0.85), p < 0.0001 |
| All-cause mortality | — | — | registry HR 0.83 (0.71–0.97), p = 0.0217 |
| Renal composite (≥50% sustained eGFR decline, ESRD, renal death) | 28 | 39 | registry HR 0.71 (0.44–1.16), p = 0.1681; not significant |
| KCCQ total symptom score | — | — | registry win ratio 1.18 (1.11–1.26), p < 0.0001 |

This is a **randomized placebo-controlled perturbation with excellent clinical controls**, so the effect of assignment to dapagliflozin on HFrEF outcomes is causal within the trial. It does not identify SLC5A2 as the disease gene or prove that all benefit is mediated by SGLT2: a small molecule can have secondary targets and a cascade of renal, hemodynamic and metabolic consequences. The non-significant renal composite neither proves nor refutes renal mediation. No genotype-by-treatment interaction, target occupancy in patient kidney, or formal mediation analysis of urinary glucose/Na⁺ is present in the registry results.

**Link 1 strength statement.** The expression and structural data provide **direct measurement** of a kidney-specific transporter and **independent convergence** for a plausible cardiorenal mechanism; the RCT provides **causal evidence for drug effect**; common-variant genetics provides a **negative association**; no **causal human disease-target perturbation** exists in the public data examined. Therefore the HFrEF–SLC5A2 link is at most a strong mechanistic prediction with indirect pharmacologic support, not a causal link.

---

# Link 2: Dapagliflozin ↔ human SGLT2

## 2.1 Identity and direct density evidence

A UniProt-sequence search of RCSB returned 12 experimental human SGLT2 polymer entities: `7VSI`, `7YNJ`, `7YNK`, `8HB0`, `8HDH`, `8HEZ`, `8HG7`, `8HIN`, `9KKQ`, `9KKW`, `9KL0`, `9KMN`. Entry `8HEZ` is a 2.8 Å cryo-EM human SGLT2–MAP17 complex with nonpolymer ligand `LE6` and Na⁺; associated map `EMD-34705`. RCSB reports 197,695 particles, FSC 0.143 resolution 2.8 Å, Q-score 0.617 and all-atom inclusion 0.808.

PubChem CID 9887712 has formula C21H25ClO6, molecular weight 408.9, isomeric SMILES `CCOC1=CC=C(C=C1)CC2=C(C=CC(=C2)[C@H]3[C@@H]([C@H]([C@@H]([C@H](O3)CO)O)O)O)Cl`, InChIKey `JVHXJTBJCFBINQ-ADAARDCZSA-N`. RCSB `LE6` has the same formula and **exactly the same InChIKey and stereochemical descriptor**, establishing chemical identity without relying on a database target annotation.

The deposited map has voxels 1.107 Å and primary contour 0.0311. Interpolating it at coordinates from the mmCIF (`/app/analysis/results/em_density.txt`):

- ligand `LE6`: 28 heavy atoms, mean density 0.0747, median 0.0801, range 0.0215–0.1076; **27/28 = 96.4% above contour** (only the chlorine is below);
- protein atoms: mean 0.0625, 80.3% above contour, independently reproducing the deposited all-atom inclusion 0.808;
- 1,000 solvent-control positions >4 Å from any modeled atom: mean 0.0006, median 0, 0% above contour;
- ligand vs solvent Mann–Whitney p = 3.59 × 10^-29.

This is a **direct experimental density measurement** of dapagliflozin in recombinant human SGLT2, not a docking pose or an epitope/interface model.

## 2.2 Binding pocket and conformational state

`/app/analysis/results/structure_analysis.txt` and `LE6_contacts_5A.json` give 20 protein residues within 4.0 Å and 24 within 5.0 Å of `LE6`. Using UniProt P31639 TM assignments, the pocket is a central substrate cavity formed by **TM1, TM2, TM3, TM6, TM7, TM10 and TM12**; chain B MAP17 makes no ≤4 Å ligand contact. The 4 Å shell is:

`N75, G79, H80, G83, L84, T87, V95, F98, E99, A102, V157, V286, S287, Y290, W291, K321, F453, D454, Q457, Y526`.

Grouping ligand atoms by chemical moiety:

- **Glucose-like ring** (C16–C21, O2–O6): 11 residues and a dense polar network. Short heteroatom–heteroatom distances ≤3.6 Å are Q457 OE1–O6 2.64, S287 OG–O4 2.68, N75 ND2–O5 2.80, H80 NE2–O5 2.87, E99 OE2–O5 3.05, K321 NZ–O5/O3 3.14/3.30, W291 NE1–O4/O3 3.24/3.36, PHE98 O–O3 3.31, Q457 NE2–O2 3.36 Å.
- **Chlorophenyl aglycone**: H80, G79, E99, Q457, V157, F453; hydrophobic/aromatic contacts plus Cl–G79 O at 3.29 Å, a possible halogen-bond contact. No short polar pair qualifies as a clear hydrogen bond.
- **Ethoxyphenyl tail**: D454, T87, F98, F453, G83, Y526, L84, Q457, E99, H80, V95; T87 OG1–O1 3.45 Å is the principal polar candidate; F98, F453, L84, Y290 and V157 create the hydrophobic/aromatic enclosure.

Because the resolution is 2.8 Å, these are **measured coordinate distances and hydrogen-bond candidates**, not proton-resolved hydrogen bonds or energy decomposition.

### Conformational classification with state controls

I built a 0.75 Å local cylindrical grid (radius 12 Å, z = ±22 Å) around the ligand centroid, blocked protein heavy atoms inflated by van der Waals radius + 1.0 Å probe, and flood-filled to extracellular and cytoplasmic planes. The membrane normal was computed from TM-helix principal axes, not assumed from PDB coordinates.

At probe 1.0 Å and radius 12 Å (`/app/analysis/results/flood_channel.txt`):

| Structure | Deposited state / ligand | Extracellular end nodes | Cytoplasmic end nodes |
|---|---|---:|---:|
| **8HEZ** | dapagliflozin `LE6` | **58** | **0** |
| 7VSI | empagliflozin | 73 | 0 |
| 8HDH | canagliflozin | 71 | 0 |
| 8HG7 | sotagliflozin | 54 | 0 |
| 8HB0 | TA1887 | 64 | 0 |
| 8HIN | phlorizin | 22 | 835 |
| 7YNJ | AMG, occluded | 0 | 0 |
| 9KKQ | glucose analog, occluded | 0 | 0 |
| 9KMN | glucose analog, inward | 0 | 161 |
| 7YNK | apo, inward; substrate-site projection | 0 | 154 |

The controls behave as their deposited states predict: occluded is closed on both sides, inward is cytoplasmic-connected, phlorizin is inward-like, and gliflozin complexes are extracellular-connected only. The 8HEZ assignment is robust to probe radii 1.0/1.2/1.4 Å and cylinder radii 10/12/14 Å: extracellular nodes 6–200, cytoplasmic nodes always 0. At a water-sized 1.4 Å probe and radius 12, 17 extracellular nodes still remain.

Independent Cα-distance clustering (`/app/analysis/results/conformation.txt`): 8HEZ has all-CA RMSD 0.74–0.95 Å to the inhibitor cluster (8HB0, 8HG7, 8HDH, 7VSI), 2.02 Å to occluded 7YNJ, 2.07 Å to occluded 9KKQ and 2.74 Å to inward-apo 7YNK; TM-core RSMDs are 0.17–0.51 Å to the inhibitor cluster, 1.90 Å to 7YNJ and 2.33 Å to 7YNK. The state conclusion is therefore **outward-open**: extracellular vestibule open, intracellular gate closed. It is a coordinate/grid measurement plus independent convergence with state-labelled controls, not simply a depositor title.

## 2.3 Selectivity against SGLT1 (SLC5A1)

### Sequence and measured-pocket comparison

Global alignment of P31639 and P13866 (`/app/analysis/results/compare_pockets.txt`) yields 661 aligned positions and 391 identities (59.2%). Of the 20 SGLT2 residues within 4 Å of dapagliflozin, 16 are identical in SGLT1; of 24 residues within 5 Å, 18 are identical. Non-identical pocket positions include:

`V95→I98`, `V157→A160`, `L283→M283`, `V286→L286`, `S287→T287`, `S460→T460` (SGLT2→SGLT1 numbering). Y526 is conserved; the adjacent SGLT1 H525 is an LX2761 contact. Several SGLT1 substitutions are bulkier (V→I/L, L→M, S→T), consistent with a narrower/different aglycone vestibule, but this is a **structural prediction**, not a proven selectivity determinant without mutagenesis or free-energy measurement.

An RCSB sequence search for human SGLT1 gave four structures: `7SL8`, `7SLA`, `7WMV` (LX2761 bound) and `7YNI` (substrate-bound occluded); **none contains dapagliflozin/LE6**. Superposing 7WMV chain A on 8HEZ using 579 sequence-matched Cα atoms gives RMSD 1.69 Å. The experimentally observed LX2761 centroid is 2.7 Å from the LE6 centroid, with minimum inter-ligand atom distance 0.17 Å, so the SGLT1 inhibitor occupies the homologous pocket; LX2761 is a larger molecule reaching extra residues (`/app/analysis/results/sglt1_pocket.txt`). Its 21 measured ≤4 Å SGLT1 contacts map to 21 SGLT2 positions, **16 shared** with the dapagliflozin contact set; LE6-only positions are 79, 83, 157, 526; LX2761-only mapped positions are 273, 274, 283, 460, 525. I also projected SGLT1 atoms onto the superimposed LE6 coordinates: 18 residues fall within 4 Å, but this is explicitly a **cross-structure coordinate projection**, not docking and not a claim that dapagliflozin binds SGLT1.

### Quantitative pharmacology

PubChem BioAssay IUPHAR-DB deposits AID 1346950 (`Human Sodium/glucose cotransporter 1`) and AID 1346965 (`Human Sodium/glucose cotransporter 2`) give compiled pIC50 values for CID 9887712: 6.4 on SGLT1 and 9.3 on SGLT2. Converting pIC50 to molar concentration:

- SGLT2: 10^-9.3 M = **0.501 nM**;
- SGLT1: 10^-6.4 M = **398 nM**;
- ΔpIC50 = 2.9, so **10^2.9 = 794.3-fold lower IC50 for SGLT2**.

Seven shared ligands have pIC50 values on both targets; their computed SGLT2/SGLT1 selectivity spans 20.0–2511.9 fold, so the compilation discriminates among ligands and dapagliflozin is not an isolated ceiling artifact. Nevertheless, the two dapagliflozin values come from different primary references/assays, and PubChem provides compiled pIC50 rather than underlying concentration–response points. Thus **794-fold is an approximate, independent convergence measurement, not a paired curve fit**. I did not use ChEMBL or BindingDB target/activity queries for this number.

**Link 2 strength statement.** Direct engagement with human SGLT2 reaches **causal/direct measurement**: chemical identity, experimental EM density, a measured 20-residue interface and an outward-open state with orthogonal conformational controls. Selectivity reaches **independent convergence** between compiled human inhibition measurements and experimental structures of both paralogs, but a residue-level *dapagliflozin–SGLT1* binding interface is missing. To raise the selectivity mechanism from convergence to causal residue-level measurement would require paired SGLT1/SGLT2 concentration–response curves under identical conditions, mutagenesis of the six substituted pocket residues, and ideally a dapagliflozin-bound SGLT1 structure or patient-relevant occupancy measurement.

---

## Controls, limitations and what remains uncertain

**Controls used**

- Paralog SLC5A1 as reciprocal-tissue control; sample-level distributions and Mann–Whitney rather than a single median; HPA single-cell consensus.
- Local Bonferroni, genome-wide significant SNP count in HERMES, and 80%-power OR calculations; state-labelled occluded/inward structures as conformational controls; solvent-density controls; other-ligand pIC50 selectivity range; randomized placebo arm and standard-of-care background in the trial.
- Orthogonal structure comparisons: substrate-bound hSGLT2, inhibitor-bound hSGLT2, inhibitor-bound hSGLT1, apo/inward hSGLT2.

**Limitations**

- GTEx and HPA are observational RNA measurements; HPA is a consensus matrix, not raw cell-level counts. Low-level TPM/nCPM can reflect ambient RNA or mapping ambiguity.
- HFrEF GWAS files are sparse imputed/common-variant summaries with MAF ≥0.01; they cannot exclude rare coding, structural or regulatory effects. Cross-ancestry meta-analysis can hide ancestry-specific effects; local p-value inflation differs between the two studies.
- No colocalization or valid MR was possible: kidney cortex has q = 0.50 for SLC5A2 and zero significant SLC5A2 pairs. The one diagnostic instrument comes from lung/pancreas, where SLC5A2 expression is biologically marginal.
- gnomAD constraint shows LoF tolerance but no HFrEF phenotype; IMPC assertions are categorical and not a cardiac/renal-flux experiment.
- The cryo-EM structure is a recombinant SGLT2–MAP17 complex at 2.8 Å. It measures a binding-competent state, not occupancy or flux in a patient's proximal tubule. Hydrogen atoms are not resolved; short polar contacts are candidates.
- The pIC50 selectivity is cross-assay and lacks underlying dose-response points. No dapagliflozin-bound SGLT1 structure was present among the four RCSB SGLT1 entries, and no residue-mutagenesis series was included in the raw datasets used here.
- ClinicalTrials.gov results are aggregate and lack patient-level mediation data. The renal composite is underpowered/non-significant and cannot arbitrate the cardiorenal mechanism.

**Missing observation that would settle the complete chain**

A human experiment that changes SLC5A2 specifically and measures HFrEF outcomes plus a renal target-engagement biomarker: for example, a well-powered rare-LoF/coding-variant burden or valid kidney proximal-tubule cis-pQTL MR with colocalization, or a trial with genotype-stratified SLC5A2 loss of function and measured urinary glucose/Na⁺ flux, proximal-tubule occupancy, and HF hospitalization/cardiovascular death. A CRISPR knockout/rescue in human proximal-tubule cells with dapagliflozin and measured Na⁺/glucose flux would add a controlled cellular perturbation, but would still need the in-vivo disease link. Without such an observation, the disease-target link stays weak even though the target-drug link and the clinical drug effect are strong.

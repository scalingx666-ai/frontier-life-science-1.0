# Establishing KLKB1 in HAE and lanadelumab engagement, rebuilt from raw public data

**Bottom line.** The two links have different evidentiary status. The **target–drug** link is a *direct measurement*: X-ray co-crystals of the DX-2930 (= lanadelumab) Fab with the human KLKB1 protease domain give a reproducible, active-site-blocking interface; a regulatory pharmacology panel gives quantitative functional selectivity. The **disease–target** link reaches *causal / perturbation-with-controls* strength through convergent Mendelian human genetics of the kallikrein–kinin cascade plus a randomized, placebo-controlled, quadruple-masked trial of the same Fab, but the causal genetics hits the **inhibitor and the substrate/activation machinery**, not the KLKB1 locus itself. No docking score, epitope prediction, or literature conclusion was used as evidence; no weak link is promoted here.

---

## 1. Data and processing

| Raw data | Access / files | Processing |
|---|---|---|
| ClinVar assertions (E-utilities esearch + efetch VCV XML) | `/app/analysis/data/clinvar_hae_efetch.json`, `clinvar_f12_efetch.json`; scripts `clinvar_genetics.py`, `clinvar_details.py` | gene/trait count queries on `db=clinvar`; XML parsed with lxml into `tables/clinvar_hae_variants.tsv` (535 HAE-trait records), `tables/clinvar_f12_all_variants.tsv` (346 F12 records); Fisher exact tests vs the **whole ClinVar background** (4,718,227 variants; 551 HAE-trait), BH FDR; classification, review status, variant type, HGVS protein change extracted; Poisson expectations for zero-count genes |
| gnomAD v4.1 constraint metrics (95,546,041-byte TSV from the public S3 release) | `data/gnomad.v4.1.constraint_metrics.tsv` | filtered to `canonical==True OR mane_select==True` (36,849 rows / 18,182 genes); LOEUF = `lof.oe_ci.upper`, pLI, observed/expected LoF → `tables/gnomad_constraint.tsv` |
| UniProt reviewed human entries + features | `data/uniprot/*.json` (28 genes) | extracted Peptidase-S1 / Apple domains, chains, active sites, cleavage sites, peptides, reactive bonds, sequences → `tables/uniprot_cascade_features.tsv` |
| RCSB PDB mmCIF coordinates | `data/4OGY.cif` (2.1 Å), `4OGX.cif` (2.4 Å), `4PUB.cif` (1.75 Å), `9VWT.cif`, `2ANY.cif`, `5TJX.cif`, `6O1S.cif`, `7QOX.cif`, `7QOT.cif`, `8W18.cif`, `7F2O.cif`, plus 8 homolog protease structures | gemmi parsing; `structure_utils.py` supplies cKDTree heavy-atom contacts (<4 Å), Shrake–Rupley SASA (probe 1.4 Å, element radii, 480–960 sphere points), Kabsch superposition on BLOSUM62-aligned Cα; IMGT CDR assignment from `tables/sabdab_imgt_numbering.tsv` (SAbDab2 numbering of 4OGY, an allowed antibody-structure resource) |
| ClinicalTrials.gov API v2 posted results | `data/NCT02586805.json` | delta-method reconstruction of log-scale SEs from posted LS means and 95% CIs; rate ratios, CIs, z-tests → `tables/trial_primary_rates.tsv`; arm labels give the code-name mapping `Lanadelumab (DX-2930)` |
| EMA EPAR public assessment report (raw pharmacology numbers) | `data/epar_takhzyro.pdf`, extracted `epar_takhzyro.txt` | only the **numerical** in vitro measurements (Ki, panel concentration, Cmax) transcribed; fold-selectivity arithmetic done in `summary_stats.py` → `tables/epar_derived.tsv` |

All scripts are in `/app/analysis/`, per-step console output in `/app/analysis/logs/`, derived tables in `/app/analysis/tables/`, figures in `/app/analysis/figures/`. No Open Targets, DrugBank, DGIdb, ChEMBL mechanism queries, BindingDB, STRING/KEGG/Reactome, PubMed/Europe PMC, Wikipedia, or the backing publication/abstract/DOI were used to obtain conclusions. PDB entry metadata was used only to *locate* coordinate files; all interface claims below come from the coordinates.

---

## 2. Methods and controls (shared)

- **Human-genetic controls:** whole-database background rate (551/4,718,227 = 1.168×10⁻⁴), phenotype-specificity controls (e.g. "factor XI deficiency", "prothrombin deficiency", "factor X deficiency"), clinical-significance and review-status filtering, and a within-gene F12 positional test; multiple-testing control by BH FDR.
- **Structural controls:** three independent crystallographic copies in two crystal forms (4OGY chains A/H/L and B/M/N; 4OGX A/H/L); free Fab 4PUB as a conformational control; four independent active-site-liganded kallikrein structures superposed on the complex (Cα RMSD 0.89–1.22 Å over 221–239 residues); benzamidine (2ANY) as an S1-pocket marker; binomial test of epitope proximity to the catalytic Ser against the antigen's own surface; 1000 random rotations of the 9VWT peptide as a null for clash specificity.
- **Selectivity controls:** pairwise BLOSUM62 global alignments of Peptidase-S1 domains, Fisher tests for epitope identity depletion, structure-based local alignments + Kabsch fits of 8 homologue protease domains, Wilcoxon paired test of epitope-vs-domain identity, and the in vitro 20-protease panel.
- **Perturbation controls:** the HELP trial is randomized, parallel-group, quadruple-masked, placebo-controlled, n=125; baseline age/sex distributions were inspected in the posted aggregate data.

---

## 3. Link 1: HAE → plasma kallikrein (KLKB1)

### 3.1 What human genetics actually says (association → Mendelian causation)

Against the whole-ClinVar background, HAE-trait assertions are enormously concentrated in a small set of genes (`tables/clinvar_global_enrichment.tsv`; `logs/clinvar_details.log`):

| gene | ClinVar variants | HAE-trait variants | fraction | OR vs all ClinVar | Fisher p | BH q |
|---|---|---|---|---|---|---|
| SERPING1 | 942 | 454 | 0.482 | 4.524×10⁴ | ~0 | ~0 |
| F12 | 346 | 60 | 0.173 | 2.016×10³ | 4.4×10⁻¹⁷⁰ | 6.2×10⁻¹⁶⁹ |
| CPN1 | 89 | 2 | 0.022 | 197.5 | 5.3×10⁻⁵ | 2.1×10⁻⁴ |
| KNG1 | 204 | 4 | 0.0196 | 172.5 | 1.3×10⁻⁸ | 1.2×10⁻⁷ |
| BDKRB2 | 87 | 1 | 0.0115 | 99.7 | 0.010 | 0.035 |
| ANGPT1 | 386 | 4 | 0.0104 | 90.3 | 1.6×10⁻⁷ | 1.1×10⁻⁶ |
| PLG | 682 | 4 | 0.0059 | 50.9 | 1.5×10⁻⁶ | 8.6×10⁻⁶ |
| SERPINA1 | 583 | 3 | 0.0051 | 44.5 | 4.9×10⁻⁵ | 2.1×10⁻⁴ |
| HS3ST6, PLAT, MYOF, PROC | 145–526 | 1 each | ≤0.007 | 16–60 | 0.017–0.060 | 0.052–0.139 (not FDR-significant) |

The SERPING1 signal is a **Mendelian loss-of-function** signal: of 454 HAE-trait SERPING1 records, 328 are strictly Pathogenic/Likely pathogenic, and 270/454 (223/328 of the strict-pathogenic ones) carry a predicted LoF allele (frameshift, nonsense, splice, insertion/deletion/duplication); 18.3% have multi-submitter/expert review. gnomAD independently shows SERPING1 is strongly LoF-constrained (canonical/MANE: pLI 0.99999, LOEUF 0.278, 4.8th percentile among canonical/MANE transcript rows; 5 observed LoF vs 37.843 expected). The dominant traits are "Hereditary angioedema type 1" (230 records) and C1-inhibitor deficiency.

Phenotype specificity is sharp: the generic coagulation proteases have their **own** Mendelian phenotypes and essentially no HAE signal (`tables/clinvar_trait_counts.tsv`): F11 — 539 "factor XI deficiency" and 0 HAE in 1,110 variants; F2 — 378 "prothrombin deficiency", 0 HAE in 517; F10 — 106 "factor X deficiency", 0 HAE in 336; PRSS1 — 0 HAE in 1,060; F12 — 57 "factor XII deficiency disease" and 57 "hereditary angioedema type 3". KLKB1 itself has 389 ClinVar variants, **0** with an HAE trait, and is LoF-tolerant in gnomAD (pLI 4.75×10⁻¹¹, LOEUF 0.974 ≈ 50.5th percentile among canonical/MANE transcript rows; 41 observed LoF vs 54.64 expected). So the human-genetic lesion is **loss of the inhibitor / gain in the activation–substrate arm**, not KLKB1 gene dosage.

**Important negative control on "absence":** under the global background rate, the expected HAE-trait variant count is only 0.045 for KLKB1, 0.130 for F11, 0.060 for F2, 0.039 for F10 and 0.124 for PRSS1 (`logs/summary_stats.log`). Zero observations are therefore statistically *uninformative* (P(≥1) = 0.04–0.12). I do **not** treat "no KLKB1 HAE variants" as evidence against KLKB1 involvement.

### 3.2 Convergence on the bradykinin-producing protease cascade (raw sequence/structure data)

UniProt feature coordinates (`tables/uniprot_cascade_features.tsv`, `logs/cascade_structures.log`) define a specific biochemical chain:

- KLKB1: 4 Apple domains (21–375), Peptidase-S1 light chain (391–638), catalytic triad His434/Asp483/Ser578; Asp572 is the S1 specificity Asp (verified by aligning chymotrypsin-numbered 2ANY Asp189 onto 4OGY residue 572 and by the benzamidine contact at 2.11/2.14 Å).
- KNG1: bradykinin = residues 381–389 = `RPPGFSPFR`; kallikrein cleavage junctions annotated at 379|380 (P1 Met379) and 389|390 (P1 Arg389), ACE inactivation at 387|388. The C-terminal P1 Arg matches the Asp572 S1 pocket; the N-terminal junction is not a canonical basic P1, so **exosite recognition matters**.
- SERPING1 (C1-INH): reactive bond 466|467 with P1 **Arg466** — the bait for a trypsin-like S1 pocket.
- F12: disordered/proline-rich activation region 298–359; chain features imply the activation cleavage at 353|354.

Measured structures support each step (`tables/cascade_interfaces.tsv`): KLKB1 Apple domains bind kininogen-1 light-chain peptides in 7QOX (291 heavy-atom contacts, 29 H-bonds, 1,802 Å² buried surface; F11 Apple domains in 7QOT give a comparable 211 contacts, 16 H-bonds, 1,780 Å² — so kininogen binding is *not* unique to KLKB1); C1-INH Arg466 guanidinium sits 3.35 Å from the C1s S1 Asp626 and 2.21 Å from C1s Ser627 O in the 8W18 Michaelis complex (205 contacts, 23 H-bonds, 1,289 Å²), demonstrating serpin P1-Arg engagement of an S1 pocket; bradykinin is bound by BDKRB2 in 7F2O (137 contacts, 15 H-bonds, 894 Å²).

Genetic–biochemical intersection is concrete: the pathogenic HAE6 KNG1 variant `p.Met379Lys` (`tables/clinvar_hae_variants.tsv`) replaces the P1 residue at the annotated kallikrein junction 379|380 with a basic residue (**sequence-based mechanistic prediction**, not a measured cleavage rate). The other pathogenic HAE6 variant `p.Pro574Ala` lies near, but outside, the crystallized kininogen exosite peptide (7QOX chain D/C corresponds to UniProt KNG1 ~581–609, offset +18), so no direct contact is claimed for it. For F12, high-confidence HAE3 variants are `p.Thr328Arg`, `p.Thr328Lys`, `p.Gln300_Thr305dup`, all in the UniProt 298–359 disordered activation region upstream of 353|354; **strict** (Pathogenic/Likely pathogenic) HAE3 F12 variants with protein positions fall in that region 3/5 times vs 20/167 for non-HAE F12 variants (OR 11.025, Fisher p = 0.0176; `tables/f12_strict_region_enrichment.tsv`). With *all* 60 HAE-trait F12 records (mostly VUS/benign/conflicting, often dual-asserted for FXII deficiency), the same test is **not significant** (OR 1.98, p = 0.129) — a deliberate weak-link check.

### 3.3 Randomized perturbation with controls (causal)

The HELP trial `NCT02586805` tested the very Fab crystallized with KLKB1 (`Lanadelumab (DX-2930)` in the posted arm labels). Posted LS mean attack rates (95% CI) were placebo 1.967 (1.640–2.358) vs 0.480 (0.313–0.735), 0.526 (0.358–0.771), 0.257 (0.145–0.458) for 150 mg q4w, 300 mg q4w, 300 mg q2w. My log-scale delta-method reconstruction (`tables/trial_primary_rates.tsv`) gives rate ratios 0.244 (0.154–0.388), 0.267 (0.175–0.409), 0.131 (0.071–0.239), i.e. 75.6%, 73.3%, 86.9% reductions (z = −5.96, −6.09, −6.62; p = 2.5×10⁻⁹, 1.1×10⁻⁹, 3.7×10⁻¹¹), matching the posted Poisson-regression estimates (−75.609%, −73.271%, −86.921%, all adjusted p<0.001). Baseline age means were similar across arms (40.1–43.4 y). A dose/exposure-response is **not** monotonic (0.480, 0.526, 0.257), so I do not claim a graded PK/PD relationship.

**Strength of link 1: causal with independent convergence.** Mendelian human genetics (SERPING1 LoF, F12/KNG1/PLG/ANGPT1/CPN1 activation–substrate–degradation alleles), raw cascade sequence/structure data, and a placebo-controlled randomized blockade of the same enzyme converge on kallikrein-generated bradykinin as the HAE mediator, with generic coagulation proteases acting as phenotype-specific negative controls. **Against specificity:** C1-INH inhibits several proteases (C1r/C1s/FXIa/FXIIa/kallikrein), F11 shares the Apple-domain kininogen exosite, and SERPING1 genetics alone cannot isolate KLKB1; the specificity of the disease–target link depends on the *target–drug* link's measured selectivity. Clinical efficacy of an antibody could still include Fc-mediated or off-target contributions, though the co-crystal interface, active-site occlusion, no measured ADCC/CDC in the EPAR dataset, and the ≥8000-fold selectivity panel argue against that.

**Missing observations for link 1:** (i) no germline KLKB1 gain-/loss-of-function HAE allele or patient-level quantitative bradykinin/cleaved-kininogen time course under selective KLKB1 blockade in the raw data used; (ii) no direct structure of the KLKB1–C1-INH complex (8W18 is a C1s analogue, i.e. inference by homology); (iii) no ex vivo HAE-plasma experiment with a KLKB1-selective tool and a generic-protease control arm; (iv) no causal effect size for the F12/KNG1/PLG variants on kallikrein activity measured here (the activation-loop enrichment is small-n, 3/5).

---

## 4. Link 2: lanadelumab → human plasma kallikrein (KLKB1)

### 4.1 Identity of the molecule (association + direct sequence check)

PDB `_entity` descriptions name the co-crystallized Fab chains `DX-2930 HEAVY CHAIN` and `DX-2930 LIGHT CHAIN`; ClinicalTrials.gov result groups are labelled `Lanadelumab (DX-2930)` and the trial title states the study drug is DX-2930. The heavy (225 aa) and light (213 aa) chain sequences extracted from 4OGY, 4OGX and 4PUB are **identical** across all three depositions (`logs/interface_analysis.log`), so the free-Fab and complex structures are the same antibody. The antigen chain matches UniProt KLKB1 residues 391–631 exactly except for four engineered mutations (N396E, N453E, N494E, C503S; glycosylation sites removed and a free cysteine mutated) — a caveat for native glycosylated kallikrein. CDR intervals were taken from SAbDab2 IMGT numbering of 4OGY (H-CDR1 26–33, H-CDR2 51–58, H-CDR3 97–111; L-CDR1 27–32, L-CDR2 50–52, L-CDR3 89–96).

### 4.2 Direct measurement of the antibody–antigen interface

`tables/interface_summary.tsv`, `tables/interface_residues.tsv`, `tables/interface_pairs.tsv`:

| complex (PDB, resolution) | atom pairs <4 Å | H-bonds | salt bridges | epitope / paratope residues | total BSA (Å²) | CDR share of contacts |
|---|---|---|---|---|---|---|
| 4OGX_1 (2.4 Å) | 169 | 22 | 36 | 32 / 19 | 1,178.7 | 0.822 |
| 4OGY_1 (2.1 Å) | 185 | 23 | 38 | 34 / 21 | 1,209.4 | 0.822 |
| 4OGY_2 (2.1 Å, 2nd ASU copy) | 137 | 20 | 25 | 23 / 15 | 834.1 | 0.774 |

The inter-copy variation is crystal-packing/order effects, but the **22-residue core epitope is reproduced in all three copies**: H434, Y475, S478, E479, G480, D483, E527, K528, D554, Y555, D572, A573, C574, K575, S597, W598, G599, E600, G601, C602, R604, G609 (36 in the union). This is a **measured interface**, not a model. It contains catalytic His434 and Asp483, S1-pocket Asp572, and (in the union) catalytic Ser578. H-CDR3 arginines dominate the catalytic-face contacts: H:Arg105 NH1 hydrogen-bonds His434 ND1 (3.26 Å) and Asp483 OD2 (2.93 Å); H:Arg106 NH1/NH2 hydrogen-bond/salt-bridge Asp572 OD1/OD2 (2.74–3.45 Å); L-CDR2 contacts Arg604 (2.89–3.15 Å). Minimum Fab distance to Ser578 is 3.68/3.90/6.16 Å and to Asp572 2.77/2.74/2.88 Å in the three copies.

**Where the epitope sits:** 0.696–0.781 of epitope residues lie within 12 Å of the Ser578 Oγ, vs 0.128–0.136 of all antigen surface residues (binomial p = 1.0×10⁻¹⁶, 7.8×10⁻¹⁶, 1.3×10⁻⁹; `tables/active_site_proximity.tsv`). This is a within-structure control against the antigen's own surface, not a docking score.

### 4.3 Mechanism of enzymatic blockade (structural inference from measured coordinates, with controls)

Four independent ligand-bound kallikrein structures were superposed on the 4OGY antigen chain (0.89–1.22 Å Cα RMSD; `tables/blockade.tsv`):

| liganded structure | ligand atoms | atoms <2 Å from Fab | min distance (Å) | fraction ligand SASA occluded by Fab |
|---|---|---|---|---|
| 9VWT cyclic peptide inhibitor | 84 | 44 (71 <3 Å, 76 <4 Å) | 0.16 | 0.626 |
| 2ANY benzamidine (S1 marker) | 9 | 6 (all 9 <4 Å) | 0.59 | 0.537 |
| 5TJX GBT inhibitor | 39 | 28 | 0.19 | 0.556 |
| 6O1S 7SD inhibitor | 31 | 20 | 0.32 | 0.524 |

The Fab occludes 66.2% of the SASA of the catalytic cleft (residues within 12 Å of Ser578 Oγ: 750.4 → 253.8 Å²) but only 9.8% of the whole protease domain (11,484.3 → 10,359.2 Å²) — a **regional** effect. Of 20 kallikrein residues within 4 Å of the 9VWT substrate-like peptide, 14 are in the Fab epitope union (`tables/subsite_overlap.tsv`). Most strikingly, the H-CDR3 Arg106 guanidinium is 0.59 Å from the superposed benzamidine amidine moiety and 2.74 Å from Asp572's carboxylate: the antibody inserts a substrate-like P1 guanidinium into the S1 specificity pocket while CDRs cover the S1–S3 region.

Controls: (i) free Fab 4PUB aligned on bound Fab gives 1.00 Å (heavy) / 0.57 Å (light) common-Cα RMSD; CDR Cα RMSD 1.43 Å (heavy) / 0.13 Å (light); mean CDR displacement after framework-only fit 1.20 Å heavy (max 6.80 Å), 0.69 Å light — the paratope is largely pre-formed, i.e. binding is not an induced-fit artefact of one crystal form (`tables/fab_superposition.tsv`). (ii) 1000 random rotations of the 9VWT peptide near the active site gave a mean of 41.8 clashing atoms vs 44 observed (permutation p = 0.412), showing that the clash is **regional** (the whole cleft is covered) rather than pose-specific; I therefore do *not* claim a pose-specific competition assay from that control. (iii) Replication across 2 crystal forms/3 copies and 4 liganded structures. (iv) The EPAR pharmacology numbers add independent functional observations: Ki = 0.125 nM for human pKal-mediated hydrolysis of a Pro-Phe-Arg-AMC reference substrate; SPR with active-site-directed inhibitors indicated an active-site-including epitope with no affinity for prekallikrein; Western-blot assays showed dose-dependent protection of HMWK cleavage.

**Strength of the mechanism**: *structural inference from direct measurements* (competitive steric occlusion of the substrate groove by CDR3), corroborated by independent pharmacology. It is **not** a direct kinetic competition measurement against macromolecular kininogen, and no docking was performed. Ki was measured with a small synthetic peptide substrate; caveats on translating that to HMWK cleavage are stated below.

### 4.4 Selectivity against closely related human serine proteases (direct functional measurement + structural prediction)

**Direct measurement (regulatory raw numbers, our arithmetic):** the EPAR records Ki = 0.125 nM for human plasma kallikrein, and no inhibition of 20 related serine proteases (activated protein C, C1s, cathepsin G, FVIIa, FXa, **FXIa**, FXIIa, granzyme B, hepsin, matriptase, neutrophil elastase, plasmin, thrombin, tPA, KLK1/2/5/12, trypsin, urokinase) at lanadelumab concentrations ≥1 µM. From these numbers: **≥8,000-fold** functional selectivity floor (1,000 nM / 0.125 nM); the expected clinical Cmax at 300 mg q2w is 240 nM = 1,920× Ki, and the panel concentration is 4.17× Cmax (`tables/epar_derived.tsv`). Species orthologues (Ki 0.300 mouse, 0.170 rat, 0.069 cynomolgus, 14.1 nM rabbit) show that even a single species' kallikrein can lose ~113-fold potency — an internal control that the assay detects differential engagement among very similar proteases.

**Structural prediction — and its failure mode.** I aligned the measured 22-residue core epitope across Peptidase-S1 domains of the human family (`tables/epitope_conservation.tsv`) and across eight superposed homologue structures (`tables/structural_selectivity.tsv`). Epitope sequence identity is **not** depleted relative to the domain average: F11 0.714 vs 0.676 overall; F12 0.600 vs 0.391; PLG 0.579 vs 0.371; F2 0.636 vs 0.412; F10 0.682 vs 0.367; PRSS1 0.550 vs 0.415; KLK1 0.381 vs 0.383; C1S 0.682 vs 0.376 (mean difference +0.179, Wilcoxon one-sided p = 0.0078 for *greater* epitope conservation). That is a **negative result** and is reported as such: because the epitope contains catalytic triad/S1 residues, simple sequence conservation cannot explain or predict selectivity. Structural divergence is also modest for the closest homologue (F11: 1.685 Å alignment RMSD, 0.958 Å mean epitope Cα deviation, 3 epitope positions >2 Å), with larger deviations for C1S (2.729 Å mean, 9 >2 Å) and others (1.09–1.71 Å) (`tables/epitope_structural_summary.tsv`). Thus selectivity must arise from fine loop geometry/chemistry plus the exact CDR3–S1 insertion, **not** from a non-conserved epitope sequence. Homology-based clash counts after superposition (6–53 atoms <2 Å from the Fab for homologues, 9 for the apo-KLKB1 control) are alignment-error-sensitive and are treated only as a weak prediction, never as binding evidence.

**Strength of selectivity**: *direct measurement* (functional inhibition panel at ≥1 µM, ≥8,000× selectivity floor) with *independent convergence* from the crystal interface (CDR3 inserted into KLKB1's S1 pocket), free-Fab controls, and the in vitro orthologue/active-site SPR data. **Missing:** quantitative Kd/IC50 for each of the 20 proteases (only a single high concentration with no inhibition was recorded), a lanadelumab co-crystal with any off-target protease, alanine-scan/HDX-MS independent epitope validation, and a kinetic competition assay with macromolecular kininogen substrate. Without these, the *structural* explanation of selectivity remains a prediction, while the *fact* of functional selectivity is measured.

### 4.5 Identity/interface/mechanism/selectivity summary

| component | strength | key support |
|---|---|---|
| DX-2930 ↔ lanadelumab | direct sequence identity + code-name association | identical H/L sequences in 4OGX/4OGY/4PUB; trial group labels |
| Fab–KLKB1 interface | **direct measurement** (X-ray) | 3 crystallographic copies, 834–1,209 Å² BSA, 22-residue core epitope, catalytic-face contacts |
| Enzymatic blockade mechanism | structural inference from measured coordinates + independent pharmacology | 66.2% cleft SASA occlusion, 14/20 groove residues in epitope, CDR3 Arg at S1, Ki 0.125 nM |
| Selectivity | **direct functional measurement** + weak structural prediction | 20-protease panel at ≥1 µM (≥8,000×), epitope is *more* conserved than domain average (prediction fails) |

---

## 5. Conclusions and remaining uncertainty

1. **Disease–target:** causal/convergent for *kallikrein enzymatic activity* in HAE, not for KLKB1 germline variation. Human genetics hits the inhibitor (SERPING1: OR 4.5×10⁴, 328/454 strict pathogenic, 270 LoF-like, pLI ≈ 1), the upstream activator (F12: OR 2.0×10³; strict HAE3 alleles in the 298–359 activation region, OR 11.0, p = 0.018), the substrate (KNG1: OR 172.5, `p.Met379Lys` at the kallikrein junction) and bradykinin handling (PLG, ANGPT1, CPN1, BDKRB2); generic coagulation proteases have large, phenotype-specific ClinVar signals but no HAE enrichment. Randomized placebo-controlled blockade of the enzyme reduces attacks by 73–87% (our RR CIs exclude 1). Weak/negative components: no KLKB1 HAE allele (statistically uninformative absence), SERPING1 pleiotropy, F11's shared kininogen exosite, small-n F12 activation-loop test, non-monotonic dosing, and single-variant noise (SERPINA1, HS3ST6, MYOF, PLAT, PROC, C1S).
2. **Target–drug:** direct engagement of human KLKB1 by lanadelumab with a measured active-site-adjacent interface and measured functional selectivity. The blockade mechanism is steric/active-site occlusion (structural inference with multiple measured controls), not a docking result and not a claim of covalent or allosteric catalytic chemistry. No affinity for the zymogen (prekallikrein) was measured in the pharmacology data; the co-crystals used an engineered, deglycosylated protease domain.
3. **What would upgrade the weak parts:** patient-level bradykinin/cleaved-HMWK pharmacodynamics with a KLKB1-selective perturbation and a protease-panel control; a KLKB1–C1-INH complex structure; full Kd/inhibition curves for the 20-protease panel; independent epitope mapping (HDX/alanine scan); macromolecular-substrate competition kinetics; and a native glycosylated full-length kallikrein–lanadelumab structure.

**Files:** `/app/analysis/*.py` (analysis code), `/app/analysis/tables/*.tsv` (derived outputs), `/app/analysis/logs/*.log` (command outputs), `/app/analysis/figures/*.png` (3 summary figures), `/app/analysis/data/` (raw downloads).

# CFTR p.Phe312del: mechanism and ivacaftor engagement

## Verdict and evidence grades

| Link / claim | Strongest public evidence | Grade | Conclusion |
|---|---|---|---|
| F312del changes channel function | WT-versus-F312del single-channel measurements; lower open probability (`Po`) and longer interburst interval (`IBI`), with unchanged mean burst duration (`MBD`) and near-WT maturation; reproduced in stable clones and a forskolin concentration-response | **Controlled perturbation + direct electrophysiological measurement + independent convergence** | A **partial gating/function loss** is attributable to the deletion in the tested constructs. This is causal for the cellular biophysical phenotype, not for clinical cystic fibrosis (CF). |
| F312del is a CF-causing/disease-relevant allele in humans | Three `F312del/F508del` individuals, three `F508del/WT` carriers and 12 `WT/WT` controls with mean ΔIsc; no detectable group difference, but very wide confidence intervals | **Association only (null/underpowered)** | A measurable, CFTR-specific channel phenotype is disease-relevant in principle, but the human data favor a **carrier-like, non-severe** phenotype and do **not** establish disease causality. |
| Ivacaftor directly engages F312del | Vehicle-controlled 10 nM–10 µM VX-770 dose series on F312del: no increase in `Po` or current amplitude; direct VX-770 coordinates in F312-containing, non-F312del CFTR structures place the WT F312 side chain 3.6–3.9 Å from drug | **Direct measurement of the WT-like pocket; controlled negative functional perturbation for F312del; structural prediction for the deletion** | **No direct engagement of F312del is established.** The data support loss of productive potentiation and explain it structurally, but do not distinguish no binding from nonproductive binding to the mutant. |
| F312 belongs to a potentiator site | Two independent VX7-bound coordinate records, one GLPG1837-bound record, overlapping contact shells and aligned ligand positions | **Direct coordinate measurement + independent structural convergence** | F312 is a contact residue of a recurring potentiator pocket in constructs that **retain** F312. Extrapolating the pocket geometry to F312del remains a prediction. |

**Short answer to the two questions.** (1) F312del causes a partial, primarily gating-based loss of CFTR function: `Po` falls 34%, `IBI` rises 71%, mature-band processing is essentially preserved, and transcript-normalized / maximal macrocurrent function is about one-half of WT. Human-genotype ΔIsc data do not show a severe CF-like group difference, so disease causality is not established. (2) No public observation directly measures ivacaftor bound to F312del or saturable drug occupancy on that mutant. The strongest mutant-specific measurement is a controlled concentration-response showing no potentiation; the strongest structural measurement identifies F312 as an ivacaftor contact in WT-like CFTR. A structural prediction that the deletion removes this contact must not be promoted to a binding measurement.

## Sources, observation units, and reproducibility

### Primary numeric file

`/app/data/raw/jci.insight.148841.sdd1.xlsx`, downloaded from the supplied CloudFront numeric workbook; SHA-256 `081dfa76f0bfa4a24516b5d0816095684fe2c5c2a4a89118f3b808b97bdcd666`. Six visible sheets were used only as observation-level values and measurement metadata:

| Sheet | Raw cells / observation unit | Comparators and metadata |
|---|---|---|
| `Source Data for Figure 2` | `B7:B9`, `D7:D9`, `F7:F18`: one individual-level mean ΔIsc in µA, each the mean of four technical replicates; biological `n=3,3,12` | `F312del/F508del`, `F508del/WT`, `WT/WT` |
| `Source Data for Figure 4` | `B:I` in rows `6/7` (current amplitude), `15/16` (`Po`), `24/25` (`MBD`), `33/34` (`IBI`); numbered columns 1–8 are replicate observations; `n=8` each except `n=5` for F312del MBD/IBI | WT and F312del; `Po` is dimensionless; the workbook does **not** state amplitude/MBD/IBI units, so only relative effects are interpreted |
| `Source Data for Figure 5` | `B:I` rows `6:10` (amplitude) and `18:22` (`Po`); `n=8,5,8,6,3` | Vehicle control, 10 nM, 100 nM, 1 µM, 10 µM VX-770 (ivacaftor) on F312del |
| `Source Data for Figure 6A` | `B:D` rows `6:8` and `21:23`; three independent measurements each | Band C/(Band B+Band C), normalized to Na⁺/K⁺-ATPase; HEK293 transient F312del/F508del/WT and CFBE stable WT/F312del clones 1/2 |
| `Source Data for Figure 6B` | `B4:E12`: Ct values for CFTR2, CFTR5 and HPRT1, arranged as 3 technical rows × 4 qPCR samples per primer set; `B20:B23` and `C57:C87`: ΔIsc in µA/cm²; `E57/E70/E75/E79`: clone-level relative mRNA inputs | Primer metadata for CFTR2 (exons 18–19) and CFTR5 (exons 24–25), HPRT1 normalizer, and the calibration factor 242.61 from a 24-clone WT mRNA/function standard curve |
| `Source Data for Figure 7` | `A6:A11`: forskolin µM; `B:S` rows `6:11`: mean ΔIsc in µA/cm², SEM and `n` (`n=2` for F508C, otherwise `n=3`) | F312del clones 1/2, G551D clones 4/5, WT and F508C |

Cached formula results (`AVERAGE`, `STDEV.S`, `SEM`), precomputed fit values and p-value/statistics annotations were **not** used as computational evidence. Every mean, SD, effect, p-value, confidence interval, EC50 and distance below was recalculated from the raw numeric cells or raw coordinates.

### Coordinate and sequence files

- RCSB entry/nonpolymer/polymer-entity JSON in `/app/data/raw/rcsb_entry/` and `/app/data/raw/rcsb_polymer_entity/`; coordinate files `/app/data/raw/cif/6O2P.cif`, `/app/data/raw/cif/6O1V.cif`, `/app/data/raw/cif/8EIQ.cif`.
- RCSB search results `/app/analysis/logs/rcsb_ivacaftor_search.json`; full-text searches for `F312del` and `Phe312del` returned HTTP 204 (no entry).
- UniProt `P13569`: `/app/data/raw/P13569.fasta` and `/app/data/raw/P13569.txt`.

Executed analyses and logs are: `/app/analysis/recalc_workbook.py` → `/app/analysis/logs/recalc_workbook.log`; `/app/analysis/structure_geometry.py` → `/app/analysis/logs/structure_geometry.log`; `/app/analysis/sequence_check.py` → `/app/analysis/logs/sequence_check.log`; `/app/analysis/structure_alignment.py` → `/app/analysis/logs/structure_alignment.log`; and `/app/analysis/multiplicity_checks.py` → `/app/analysis/logs/multiplicity_checks.log`. Per-entry atom tables are under `/app/analysis/tables/`.

Rerun the calculations from `/app/analysis` with:

```sh
python3 recalc_workbook.py
python3 structure_geometry.py
python3 sequence_check.py
python3 structure_alignment.py
python3 multiplicity_checks.py
```

## Construct identity and structural anchoring

UniProt `P13569` is 1,480 residues; residue 312 is phenylalanine and residues 299–319 are annotated as a transmembrane helix (TM5). The local WT sequence 304–316 is `YFNSSAFFFSGFF`. The 6O2P, 6O1V and 8EIQ coordinate records all retain `PHE312`, with residue 304–316 exactly `YFNSSAFFFSGFF`; this was checked against both the UniProt sequence and CA coordinates.

Structure metadata identifies the constructs:

| PDB | Resolution / ligand | Construct metadata relevant to interpretation |
|---|---|---|
| `6O2P` | 3.3 Å; VX7 (ivacaftor), auth chain A residue 1512 | Human CFTR with engineered E1371Q and a 9-residue C-terminal expression tag; F312 present |
| `6O1V` | 3.2 Å; LJP (GLPG1837) | Same E1371Q/tag background; F312 present; independent potentiator comparator |
| `8EIQ` | 3.0 Å; VX7 plus elexacaftor/tezacaftor | Human CFTR with ΔF508 and E1371Q; F312 present; numbering after residue 508 is shifted by one |

Thus these are **F312-containing** constructs, not F312del structures. Their `_struct_ref_seq` and `_struct_ref_seq_dif` records explicitly map the chain to P13569 and list E1371Q, the expression tag or ΔF508; no F312 deletion is listed. RCSB full-text searches for `F312del`/`Phe312del` returned no entry. The structural claim below is a direct measurement of the WT-like site, not a direct measurement of the mutant.

## Link 1: disease → target mechanism

### 1. Human genotype association is null and underpowered

Recalculated individual-level ΔIsc means ± SD were `8.50 ± 2.11` µA for `F312del/F508del` (`n=3`), `9.03 ± 4.31` for `F508del/WT` (`n=3`) and `12.87 ± 5.22` for `WT/WT` (`n=12`). One-way ANOVA gives `F=1.466`, `p=0.2620` (Welch `p=0.193`; Kruskal–Wallis `p=0.161`). The compound-heterozygote group differs from WT/WT by −4.37 µA (95% CI −8.76 to +0.025, Welch `p=0.0511`) and from carrier controls by −0.53 µA (95% CI −9.51 to +8.44, `p=0.860`).

`F508del/WT` is the correct carrier comparator because it supplies one WT allele and one severe loss-of-function allele; `WT/WT` supplies the normal reference. The three-person F312del group has a mean almost identical to the carrier group, so the clinical observation is **association-level evidence against a fully penetrant severe CF electrophysiological phenotype**, but the CIs are too broad to assert equivalence. No randomized or corrected-genotype human perturbation is present.

### 2. Direct single-channel measurements isolate a gating defect

| Endpoint, raw-cell means | WT (`n=8`) | F312del (`n=8`, except MBD/IBI `n=5`) | F312del effect | Recalculated two-sided test |
|---|---:|---:|---:|---|
| Current amplitude | −0.77519 | −0.71136 | 8.2% smaller absolute amplitude | Student `t(14)=−3.415`, `p=0.00418`; Welch `p=0.00419`; Holm-adjusted across four endpoints `p=0.0126` |
| `Po` | 0.423944 | 0.278435 | **−34.3%** | `t=5.651`, `p=5.98×10⁻⁵`; Holm `p=2.39×10⁻⁴`; WT−mutant difference 0.1455 (95% CI 0.0902–0.2009), Cohen `d=2.83` |
| `MBD` | 127.57 | 137.61 | +7.9%, not significant | `p=0.317` (Holm `0.317`; Welch `0.274`) |
| `IBI` | 162.13 | 277.63 | **+71.3%** | `p=0.0171` (Holm `0.0342`; Welch `0.0395`); WT−mutant difference −115.5 (95% CI −223.5 to −7.49), `d=1.60` |

The workbook annotation at `U6` says amplitude `p=0.141`; that is inconsistent with raw cells `B6:I7`, which give `p=0.00418` as above. The raw-cell calculation is used here. Cached `P6/Q6` and `P7/Q7` values do match the recalculated means/SDs, so the discrepancy is in the p-value annotation rather than the numeric observations (`/app/analysis/logs/annotation_check.log`). Because the workbook does not declare amplitude/MBD/IBI units, the amplitude result is reported as an 8.2% relative change rather than an absolute conductance.

The kinetic pattern is diagnostic: lower `Po` with a longer `IBI`, no material change in `MBD`, and only a small amplitude change. As an internal consistency check, `MBD/(MBD+IBI)` computed from the group means falls from 0.456 (WT) to 0.342 (F312del), qualitatively tracking measured `Po` (0.424→0.278); this ratio is a consistency check, not a replacement for measured `Po`.

**Grade:** direct electrophysiological measurement under a genotype perturbation, with WT as the matched comparator. It is causal for the channel-biophysical phenotype in these expression systems. It cannot by itself say whether the partial loss crosses a human disease threshold.

### 3. Processing and expression controls exclude the main alternative mechanism

- HEK293 transient: mature band fraction `0.9051` for F312del, `0.9586` for WT and exactly `0` for F508del (three measurements each). F312del−WT is −0.0535 (95% CI −0.309 to +0.202; `p=0.464`; Holm/Welch `p≈0.49`). F312del−F508del is +0.9051 (Holm-adjusted equal-variance `p=1.90×10⁻⁶`; Welch Holm `p=9.74×10⁻⁴`). F508del is the essential known-defect processing control and confirms assay sensitivity.
- CFBE stable: WT `0.8667`, F312del clone 1 `0.7500`, clone 2 `0.7633` (`n=3` each), i.e. 86.6% and 88.1% of WT. Unequal-variance comparisons Holm-adjusted give `p=0.0519` and `p=0.195`; an equal-variance Holm adjustment makes clone 1 marginal (`p=0.0406`). With only three measurements and heterogeneous variance, this is not a strict equivalence claim, but there is no F508del-like loss of mature CFTR.
- qPCR controls: the CFTR5−HPRT1 ΔCt values (`B7:E9` minus `B10:E12`, 12 pairs) give `2^-meanΔCt = 0.7914`; the mean of twelve `2^-ΔCt` values is `0.7988` with SD `0.1112` and SEM `0.0321`, reproducing the workbook's `0.79`, `0.11` and `0.04` inputs from raw Ct values. CFTR2 gives `0.6310`/`0.6165`; averaging both primer sets gives `0.7149`. HPRT1 is the housekeeping normalizer and the two CFTR primer sets are technical checks.

### 4. Expression-normalized macroscopic function and independent convergence

The workbook supplies a WT mRNA–function calibration factor of 242.61 µA/cm² per unit relative mRNA from 24 independent WT-expressing clones. For each clone, `%WT = 100 × mean(ΔIsc) / (relative mRNA × 242.61)`; for clone 2, relative mRNA was independently obtained from `ΔCt = Ct(CFTR5) − Ct(HPRT1)` as `2^-meanΔCt`. Recalculating from the raw ΔIsc values:

| Construct | ΔIsc mean, µA/cm² | Relative mRNA | Predicted WT function at same mRNA | Recalculated %WT |
|---|---:|---:|---:|---:|
| F312del clone 1 (`n=12`) | 25.204 | 0.218490 | 53.008 | **47.55%** |
| F312del clone 2 (`n=4`) | 103.837 | 0.79136 (or 0.79) | 191.99 (or 191.66) | **54.08%** (54.18% using 0.79) |
| F508del clone 1 (`n=3`) | 0.8767 | 0.467963 | 113.533 | 0.772% |
| F508del clone 2 (`n=4`) | 0.7350 | 0.575874 | 139.713 | 0.526% |

The four raw WT-clone currents in `C84:C87` average `217.91 ± 17.05` µA/cm². Normalizing to mRNA is necessary because clone 1 expresses much less CFTR transcript than clone 2; using raw current alone would mix expression level with per-channel function. Using both qPCR primer sets for clone 2 gives 59.9% WT, so the mRNA-normalized estimate is robustly in the **~48–60% WT** range. F508del demonstrates that the assay can detect <1% WT function.

A second, macroscopic assay gives similar ordering. At 10 µM forskolin, F312del clones reach `67.74` and `108.70` µA/cm² versus `156.51` for WT (43.3% and 69.5% of WT), `146.21` for F508C (93.4%), and only `8.43`/`11.54` for G551D clones (5.4%/7.4%). Refitting `y = bottom + (top−bottom)/(1 + 10^((logEC50−log10[x])·hillslope))` to the reported mean/SEM values, with SEM weights and no use of the workbook's stored best-fit values, gives fitted maxima `67.96`, `109.7`, `160.0`, `143.5`, `9.77`, `15.84` µA/cm² for C1, C2, WT, F508C, G551D-C4 and G551D-C5 respectively (`R²=0.991–0.9999`), or **42.5%, 68.6%, 100%, 89.7%, 6.1%, 9.9%** of WT. Our refit EC50s are `0.378`, `0.481`, `0.257`, `0.385`, `1.745`, `3.144` µM; F312del is only 1.47–1.87× WT, similar to F508C's 1.50×, whereas G551D is 6.8–12.3×. The phenotype is therefore predominantly reduced maximal CFTR current, not a large loss of forskolin sensitivity. These fits use summary means and SEMs because raw replicate values are not in the workbook; the observed 10 µM values are the primary comparison.

Two independent F312del clones, two maturation systems, single-channel kinetics, transcript-normalized short-circuit current and a cAMP-activation series converge on a **partial loss-of-channel-function, gating-dominant mechanism with preserved processing**. Relative to the internal severe CF benchmarks (F508del <1% WT; G551D ~6–10% of WT maximum), ~48–69% WT function is closer to a carrier state and is not, on its own, a classic severe CF-like loss. The small human genotype comparison is consistent with that interpretation.

### What is missing for disease causality

To raise the clinical link above association, the missing observations are: (i) CFTR-inhibitor-sensitive ΔIsc and sweat/airway phenotypes in a powered cohort segregating `F312del` in trans with a known severe allele, with a prespecified noninferiority/equivalence margin against matched `severe/WT` carriers; and (ii) an isogenic patient-derived epithelial comparison in which F312del is corrected to WT, or knocked into a WT background, followed by measurement of CFTR-specific ΔIsc, `Po`/`IBI` and clinical-range sweat chloride. Neither allele-specific correction nor a powered clinical segregation test is in the public numeric data.

## Link 2: target → drug engagement

### 1. Controlled VX-770 perturbation on F312del is negative

Recalculated F312del `Po` means were `0.28586` (vehicle, `n=8`), `0.26749` (10 nM, `n=5`), `0.26239` (100 nM, `n=8`), `0.23425` (1 µM, `n=6`) and `0.23945` (10 µM, `n=3`). One-way ANOVA gives `F=0.8697`, `p=0.4958` (Welch `p=0.600`; Kruskal–Wallis `p=0.816`). A log10-concentration trend across drug-exposed patches has slope −0.01273 `Po` units/decade (95% CI −0.03660 to +0.01114; `p=0.279`), i.e. no positive concentration dependence. At 1 µM, drug−vehicle is −0.0516 (95% CI −0.1158 to +0.0126); the upper bound excludes an increase greater than ~4.4% of vehicle `Po` under the Welch model. The 10 µM comparison is less precise because `n=3` (95% CI −0.2199 to +0.1270).

Current amplitude means were −0.73538, −0.72366, −0.72156, −0.71105 and −0.68900 in the same dose order; ANOVA `p=0.5647` (Welch `p=0.643`; Kruskal `p=0.393`) and log-dose slope +0.01064 per decade (`p=0.268`), i.e. a slightly smaller absolute amplitude at high concentration, not potentiation.

This is **perturbation with a vehicle control and a 1,000-fold concentration range**. It directly measures the absence of a large functional potentiator effect on F312del. It is not a binding measurement: a silent binder, an inactive drug batch, or a missing positive-control response cannot be excluded. Figure 5 has no WT or ivacaftor-responsive gating variant treated with VX-770 in the same single-channel assay; Figure 7's G551D data are a forskolin series and cannot serve as that control.

### 2. Direct coordinate measurement identifies F312 in the WT-like ivacaftor pocket

From all heavy-atom distances in the mmCIF `_atom_site` records:

| Coordinate record | Ligand | Minimum F312–ligand distance | Protein residues ≤4 Å / ≤4.5 Å |
|---|---|---:|---:|
| `6O2P` | VX7 / ivacaftor | **3.608 Å** (`PHE312 CE1`–`VX7 N11`) | 7 / 10 |
| `8EIQ` | VX7 / ivacaftor | **3.885 Å** (`PHE312 CZ`–`VX7 O13`) | 7 / 10 |
| `6O1V` | LJP / GLPG1837 | **2.869 Å** (`PHE312 CE2`–`LJP N2`) | 10 / 11 |

In `6O2P` the 4 Å shell is `F931, F305, F312, F932, S308, G930, A309`; in `8EIQ` it is `S308, F931, G930, F305, A309, F932, F312`. Six (6O2P) or three (8EIQ) of 29 VX7 atoms are within 4 Å of F312 and 16 are within 5 Å. Other ligands in the same structures are much farther from F312: ATP ≥56 Å, cholesterol/CLR ≥25 Å, elexacaftor WJX 32.4 Å, tezacaftor CV6 27.0 Å. Cα-based superposition gives only 0.159 Å RMSD between 6O2P and 6O1V and 0.772 Å between 6O2P and 8EIQ over residues <508; after superposition, ligand centroids differ by 2.63 Å (LJP vs VX7) or 0.39 Å (VX7 vs VX7), and F312 centroids by 0.292/0.326 Å. These are direct coordinate measurements and independent structural convergence for a conserved potentiator pocket involving F312.

Because F312 lies in TM5 (299–319), deleting one phenylalanine from `YFNSSAFFFSGFF` removes the observed aromatic side chain and changes TM5 helical registry. The prediction is that F312del remodels or removes part of this ivacaftor/potentiator pocket, explaining the negative dose-response. This is a **structure-based prediction**, not a measurement of the deletion's pocket, affinity or occupancy. A 3.6–3.9 Å contact in 3.0–3.3 Å cryo-EM models demonstrates co-localization/contact, not a `K_d`, covalent linkage or efficacy.

### 3. Final strength and missing observation

The strongest public evidence for the target–drug link is **independent convergence**: a direct VX7/F312 contact in two non-F312del structures, a second potentiator at the same site, and a vehicle-controlled F312del concentration-response showing no `Po` increase. It establishes F312 as part of the WT-like ivacaftor site and establishes no productive pharmacological potentiation of F312del within the precision of the functional assay. It does **not** establish direct ivacaftor engagement of F312del.

The exact missing observation is a **mutant-specific occupancy/binding measurement**: saturable binding or a bound-state structure of purified/membrane-embedded F312del-CFTR with ivacaftor (for example, cryo-EM density defining the mutant pocket, radioligand or photoaffinity labeling with unlabeled-drug competition, SPR/ITC, or another direct `K_d`/occupancy assay), measured in parallel with WT CFTR. It should be accompanied by a WT or known ivacaftor-responsive gating variant as a positive control in the same functional assay and, ideally, by restoration/abolition of a concentration-dependent response through site-directed mutagenesis. Without that, no-binding and binding-without-potentiation remain indistinguishable.

## Interpretation limits

- The human ΔIsc analysis has only three F312del compound heterozygotes and a cell-level assay's four technical replicates are not four biological individuals; absence of significance is not equivalence.
- Figure 4/5 do not declare amplitude/MBD/IBI units; effect ratios and p-values, not absolute unit-bearing conductance claims, are used.
- Figure 7 provides means/SEM/`n`, not raw replicate values; Hill fits are therefore summary-level reconstructions, while the observed 10 µM values remain model-free.
- The PDB constructs contain E1371Q, expression tags, ATP/Mg and, in 8EIQ, ΔF508 plus correctors; static bound-state coordinates at 3.0–3.3 Å do not prove the mutant's binding free energy, residence time or channel efficacy.
- All workbook formula outputs, cached summaries, fit constants and statistics annotations were excluded as evidence; where an annotation disagreed with raw-cell arithmetic, the recalculation was retained and the discrepancy noted.

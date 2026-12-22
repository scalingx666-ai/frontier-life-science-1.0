# PTGS1/PTGS2 in acute pain and fever, and ibuprofen engagement

**Bottom line.** The drug→target end of the chain is strong: seven independently determined ligand copies in four X-ray cocrystals show (S)-ibuprofen bound in the cyclooxygenase channel of *both* COX-1 and COX-2, superimposed on the arachidonate substrate site, with a conserved Arg/Tyr carboxylate anchor. Direct *binding* is therefore measured for both isoforms; direct *inhibition kinetics* and a quantitative isoform-selectivity ratio are **not** measurable from the raw sources I am allowed to use, and I do not promote structural scores or docking to a binding/affinity claim. The disease→target end is weaker: a pyrogen induces `Ptgs2` ~2.7-fold in mouse hypothalamus with vehicle/genotype/housekeeping controls, nociceptors express PGE2 (EP) receptors, but no allowed raw dataset measures PGE2 together with a thermoregulatory set-point or nociceptor sensitisation under COX perturbation plus rescue. That link stays at **perturbation with controls (mRNA level) + association/prediction**, not causality.

## 1. Provenance decisions and data used

All conclusions below come from files I downloaded and computations I ran (scripts and outputs in `/app/analysis/`, raw files in `/app/data/raw/`). NCBI GEO's FTP and `acc.cgi` were blocked from this host (misuse/Recaptcha pages), so I used the **EBI BioStudies/ArrayExpress mirror of GEO series** (`E-GEOD-*` study JSON + SDRF + per-sample processed tables, redirected to `ftp.ebi.ac.uk/biostudies/fire/...`), which serves the same raw/near-raw per-sample files.

Sources used (raw or near-raw):

| Source | Content |
|---|---|
| RCSB PDB/PDBe (`files.rcsb.org`, `data.rcsb.org`, `search.rcsb.org`) | mmCIF for `1EQG`, `4PH9`, `4RS0`, `8ET0` (ibuprofen complexes), `1DIY`, `3HS5` (arachidonate complexes); ligand dictionaries `IBP.cif`, `IZP.cif`; entry/nonpolymer REST metadata |
| PubChem PUG-REST | CID 3672 property record and 2D SDF; CID 39912 / 114864 InChIKeys; `assaysummary` for CID 3672 (5937 rows); 161 BioAssay `aid` descriptor records |
| UniProt | FASTA for `P23219` (human PTGS1), `P35354` (human PTGS2), `P05979` (ovine PTGS1), `Q05769` (murine PTGS2) |
| EBI BioStudies / ArrayExpress | `E-GEOD-34673` (GSE34673), `E-GEOD-46546`, `E-GEOD-24431`, `E-GEOD-67306`, `E-GEOD-367` metadata; SDRF/IDF; 82 per-sample expression tables; array design `A-MEXP-784.adf.txt` |
| Bioconductor annotation packages (package index, raw SQLite) | `mogene10sttranscriptcluster.db` 8.8.0, `org.Mm.eg.db` 3.24.6, `org.Rn.eg.db` 3.24.6 for probe→gene mapping |
| NCBI Gene `esummary` | verification that Entrez 19225 = mouse `Ptgs2`, 19224 = `Ptgs1` (annotation-join control) |

**Excluded on purpose (rule compliance).** I checked the provenance of every one of the **161** PubChem BioAssay AIDs that carry a COX/PTGS target for ibuprofen: `159` are `ChEMBL`-sourced, `2` are `BindingDB`-sourced (`/app/analysis/provenance_all.py`, `tables/assay_sources_all.json`). RCSB `rcsb_binding_affinity` annotations for `1EQG`/`4PH9`/`4RS0`/`8ET0` also declare `provenance_code: BindingDB`. These are mirrored/curated activity records, so **no IC50/Ki/selectivity number from them is used**. I also found (and did not use) BioStudies `S-EPMC*` literature-derived study records with fever/PGE2 titles; and I did no docking. No drug label, review, Wikipedia, DrugBank, Open Targets, DGIdb, STRING, KEGG/Reactome, ChEMBL/BindingDB activity query, PubMed/Europe PMC, doi.org or chat assistant supplied a conclusion.

## 2. Methods and controls

- **Structure mining.** RCSB full-text searches for "ibuprofen" (36 entries) and "arachidonic acid cyclooxygenase" (13 entries); entry/polymer/nonpolymer REST metadata used to select only entries with a deposited `IBP` (ibuprofen) or `ACD` (arachidonic acid) component. mmCIF atom loops parsed with Biopython `MMCIF2Dict`; only model 1, altloc `.`/`A`, heavy atoms.
- **Contact analysis.** For each `IBP` instance (identified by `_pdbx_nonpoly_scheme.asym_id` = `label_asym_id`), all protein heavy atoms within 4.5 Å were enumerated; N/O pairs <3.5 Å called polar contacts. `AA3`-converted `_pdbx_poly_seq_scheme` sequences were aligned to species UniProt sequences by a sliding-offset maximum-identity search (BLOSUM62 global alignment for human PTGS1↔PTGS2), giving PDB→UniProt→human residue maps; this was checked against the known Arg120/Tyr355/Ser530 numbering.
- **Cross-isoform structural comparison.** Kabsch Cα superposition (pre-filtered by best sequence offset, refined to mutual-nearest Cα within 2.0 Å), then ligand RMSD over matched `IBP` atom names and structurally equivalent contact residues. Amortised control: overlap of the ibuprofen pose with substrate-bound structures after independent Cα superposition.
- **Chemical identity.** `IBP.cif` InChIKey and `_chem_comp_atom.pdbx_stereo_config`, plus a signed chiral determinant at `C6` (neighbours `C1`,`C7`,`C8`) in the ideal ligand coordinates and in all seven deposited ligand copies; PubChem InChIKeys used as external identity check.
- **Interaction-score prediction (explicitly *not* an affinity).** Amber-like 12-6 vdW sum between ligand and protein/heme heavy atoms (8 Å cutoff, element `Rmin/2`, `epsilon`), no electrostatics or solvation; Welch/Mann-Whitney tests across ligand copies and correlation with diffraction resolution as a confound check.
- **Expression matrices.** All `*_sample_table.txt` files per study concatenated on probe/reporter ID; duplicate reporter IDs in the Agilent study collapsed by mean; NaN rows dropped. Array design verified from SDRF (`A-AFFY-130` = MoGene-1_0-st-v1 for three studies, `A-MEXP-784` = Agilent 4x44K rat for the fourth). Probe→gene: `probes.gene_id` (Entrez) → `genes._id` → `gene_info.symbol`; for the Agilent array, `Reporter Name` → RefSeq/EMBL/Ensembl accessions → `org.Rn.eg.db`. The Entrez join was validated against NCBI Gene.
- **Statistics.** Welch t-tests per probe, Benjamini–Hochberg FDR across all probes in each contrast; group sizes taken from SDRF factor columns, not from titles; OLS interaction term for LPS×genotype; log2 of linear Agilent intensities; E-GEOD-34673 delivered per-gene-centred log2 values (median 0; 1st/99th percentiles −0.348/+0.330), so group differences are log2 fold changes. Internal controls: `Actb`/`Gapdh`/`Rpl13a` (housekeeping), `Nfkbia`/`Il6`/`Il1b`/`Ccl2`/`Calca` (LPS/pain-positive), `Scn10a`/`Trpv1`/`Calca` (nociceptor identity), `Ptgs1` and EP receptors as specificity controls, and the whole-transcriptome FDR distribution as a null.

## 3. Link 1 — Disease → target: do COX-derived prostaglandins drive nociceptor sensitisation and the febrile set-point shift?

### 3.1 Pyrogen-induced COX-2 induction in hypothalamus — **perturbation with controls (mRNA level)**

`E-GEOD-34673`: mouse hypothalamus 3 h after intraperitoneal LPS (120 µg/kg) or saline, in WT and IL-6-KO littermates (SDRF: WT-LPS 7, WT-saline 4, KO-LPS 7, KO-saline 4; 28,815 probes). Positive control `Nfkbia` +1.356 log2 (q = 1.05e-9); `Il6` +0.286 (q = 0.00433), `Il1b` +0.350 (q = 0.0155), so the pyrogen challenge worked. 232 probes passed q<0.05 for WT LPS/saline (79 with |log2FC|>1).

- `Ptgs2` (probe 10350516): WT +1.552 (q = 0.00991), IL-6-KO +1.349 (q = 0.0429), pooled +1.450 (q = 4.01e-6); rank 25/28,815 by |log2FC| in WT (rank 133 by p).
- `Ptgs1` (10471721): pooled −0.063 (q = 0.742); `Ptges` (mPGES-1, 10481518): +0.278 (q = 0.0175); `Ptges2`, `Ptges3`, `Ptger1–4`, `Ptgds`, `Hpgds`, `Tbxas1` unchanged; housekeeping `Actb`/`Gapdh`/`Rpl13a` ~0 (q ≈ 0.87–0.99); neuronal `Trpv1`, `Scn10a`, `Scn9a`, `Calca` unchanged.
- LPS×genotype interaction for `Ptgs2`: β = −0.195, p = 0.5016 (OLS), i.e. induction is indistinguishable in IL-6-deficient animals.

This is a **controlled perturbation** showing that a febrile stimulus selectively induces the inducible cyclooxygenase (and weakly mPGES-1) in the hypothalamic tissue that contains thermoregulatory circuitry, with constitutive COX-1 and housekeeping genes as negative controls. It is *mRNA*, not PGE2 synthesis, not enzyme activity, not a temperature measurement. `E-GEOD-367` (PVH, LPS/restraint/saline × 1/3 h, 12 arrays) has only IDF/SDRF metadata in the mirror, so it adds design information but no usable expression values.

### 3.2 Nociceptors carry the PGE2 reception machinery — **association / prediction**

`E-GEOD-46546`: 10 FACS-purified NaV1.8-lineage nociceptor arrays (lumbar DRG, trigeminal, nodose), 34,760 probes, linear-intensity median 104.4. Identity controls: `Scn10a` 99.7th, `Trpv1` 95.9th, `Calca` 97.7th percentile of probe medians, `Actb` 97.8–100th. EP receptor expression: `Ptger1` (EP1) mean log2(int+1) 9.94 (83.8th percentile), `Ptger4` (EP4) 9.29 (77.5th), `Ptger3` (EP3) 7.71 (61.3rd), `Ptger2` (EP2) 6.52 (47.8th); `Ptges2` 71.2nd, `Ptges3` 86.1–95.8th, `Ptges` 60.3rd, `Ptgs1` 35.8th, `Ptgs2` 45.0th.

This supports a **prediction**: peripheral nociceptors are equipped to respond to PGE2 through EP1/EP4/EP3, so COX-derived PGE2 *could* sensitise them. Expression alone cannot establish sensitisation (no firing, Ca2+, cAMP/PKA, TRPV1 phosphorylation or threshold data), and `Ptgs2` is not notably high in nociceptors, so local synthesis by neurons is not implied.

### 3.3 Evidence against / boundary conditions — **perturbation with controls, negative result**

`E-GEOD-24431`: rat L4/L5 DRG 4 days after CFA into the paw (hyperalgesia model), 6 CFA vs 5 control arrays, 32,487 reporters after deduplication. No reporter reached q<0.05; `Ptgs2` (A_44_P472989) −0.188 (p = 0.375, q = 0.854; rank 10,200/32,487 by |log2FC|), `Ptges` −0.027 (p = 0.791), EP receptors `Ptger1` +0.042, `Ptger4` +0.102 (n.s.), `Ptgs1` −0.865 (p = 0.0092 but q = 0.759), `Actb` −0.016, `Gapdh` −0.026. The assay did detect pain/inflammation-related signals nominally (`Ccl2` +0.675, p = 0.016; `Calca` +0.204, p = 0.031), so this is not simply a dead array. **Against** a DRG-intrinsic `Ptgs2`-induction model: at day 4, COX-2 transcription is not elevated in the ganglia, consistent with prostaglandins being supplied by inflamed tissue/central or non-neuronal cells rather than by local neuronal COX-2 transcription. With n=11 and no FDR-significant probe, this is a weak negative, not disproof.

`E-GEOD-67306` (see §4.4) is a second boundary condition: chronic ibuprofen produced no transcript-level response at all.

### 3.4 Strength and the exact causal gap

**Strength of link 1: association/prediction plus perturbation-with-controls at the transcript level; NOT causal.** The chain "COX prostaglandin synthesis → nociceptor sensitisation / hypothalamic set-point shift" requires observations that no allowed raw dataset here contains:

1. **Direct metabolite measurement under perturbation**: PGE2 (or PGH2/PGE2-metabolite) concentrations in preoptic/hypothalamic tissue or CSF and in inflamed tissue, measured with a COX-1/COX-2-selective inhibitor or isoform-specific knockout plus vehicle/wild-type controls, in the same animals in which the phenotype is recorded. My expression data measure `Ptgs2` mRNA, not product.
2. **Physiological causal readouts with rescue**: telemetered core temperature / thermoregulatory set-point (e.g. preferred ambient temperature or heat-loss effector thresholds) for fever, and nociceptor excitability/Ca2+ or withdrawal thresholds for pain, in factorial design `{pyrogen/CFA,vehicle} × {COX inhibition/knockout,control} × {PGE2 or EP-agonist rescue,saline}`, plus an EP-receptor antagonist/knockout arm to establish the receptor. This is the perturbation-with-controls/causal level that would be needed; the IL-6-KO genotype in `E-GEOD-34673` is only a genotype control on transcription (interaction p = 0.5016), not a fever readout.
3. **Human genetic convergence**: a cis-eQTL/pQTL instrument for `PTGS1`/`PTGS2` colocalised with a GWAS locus for acute pain/fever (or a well-powered MR), plus the corresponding summary statistics. I did not perform MR/colocalization: no suitable raw summary statistics/instrument set for these acute phenotypes was located (the GWAS Catalog legacy REST API returned a retirement notice), and I will not manufacture an instrument from curated association text.
4. **Isoform attribution in vivo**: isoform-specific perturbation plus product measurement distinguishing COX-1 from COX-2 contributions to each phenotype.

Also worth noting: the transcript contrasts are tissue-averaged (whole hypothalamus; whole DRG), so cell-type attribution (endothelial cells, glia, macrophages, preoptic neurons) is unresolved; the CFA dataset is rat, the fever dataset mouse, the nociceptor dataset mouse, so cross-species convergence is assumed, not measured.

## 4. Link 2 — Target → drug: does ibuprofen directly inhibit the cyclooxygenases, and is isoform selectivity supported?

### 4.1 Chemical identity control

PubChem CID 3672: `C13H18O2`, MW 206.28, SMILES `CC(C)CC1=CC=C(C=C1)C(C)C(=O)O`, InChIKey `HEFNNWSXXWATRW-UHFFFAOYSA-N` (stereochemistry unspecified). The PDB chemical component `IBP` has `C13 H18 O2`, 206.281, InChIKey `HEFNNWSXXWATRW-JTQLQIEISA-N` and `pdbx_stereo_config = S` at `C6` — identical to PubChem "dexibuprofen" (CID 39912, (S)); `IZP` is the (R) enantiomer (CID 114864, `...-SNVBAGLBSA-N`). The signed chiral determinant at `C6` (neighbours `C1`,`C7`,`C8`) in the ideal `IBP` coordinates is −2.67; all **7** deposited ligand copies have the same sign (−2.336 to −2.703) and 15 heavy atoms each. So the crystals contain the (S) enantiomer, not a racemate or the (R) isomer.

### 4.2 Direct binding to *both* isoforms — **direct measurement + independent convergence**

RCSB metadata and mmCIF give four ibuprofen cocrystals (7 ligand copies):

| PDB | Protein (UniProt) | d(Å) from `_refine.ls_d_res_high` | IBP copies | Deposited title |
|---|---|---|---|---|
| `1EQG` | ovine COX-1 / PTGS1 (`P05979`) | 2.61 | 2 | 2.6 Å model of ovine COX-1 complexed with ibuprofen |
| `4PH9` | murine COX-2 / PTGS2 (`Q05769`) | 1.81 | 2 | structure of ibuprofen bound to cyclooxygenase-2 |
| `4RS0` | murine COX-2 (`Q05769`) | 2.807 | 1 | H90W COX-2 with S-ibuprofen |
| `8ET0` | murine COX-2 (`Q05769`) | 2.15 | 2 | COX-2 with alpaca nanobody F9 |

Each ligand has a 16-residue (8ET0: 15) contact shell: `V116 R120 V349 L352 S353 Y355 L359 Y385 W387 F518 M522 I523 G526 A527 S530 L531` in `1EQG` author numbering (the COX-2 entries shift by ≤1). Polar contacts are the same in all copies: ibuprofen carboxylate O1/O2 to `Arg120` NE/NH2 and `Tyr355` OH at 2.42–3.47 Å (e.g. `1EQG` chain K: O1–Arg120 NH2 2.91, O1–Tyr355 OH 2.78, O2–Arg120 NE 2.83; `4PH9` chain F: O2–Tyr356 OH 2.42, O1–Arg121 NE 2.97). This is a **direct measurement** of the physical complex, reproduced in two isoforms, two species, four depositions and seven crystallographically independent copies — **independent convergence**, not a docking prediction.

Structural superposition of `1EQG` on each COX-2 structure (315/357/367 equivalent Cα; Cα RMSD 1.09/1.00/1.00 Å) gives ibuprofen heavy-atom RMSD 1.49/1.09/1.66 Å over 15 matched atoms and 11 structurally equivalent contact positions. Sequence-based mapping to human numbering gives 16/16 shared contact positions between PTGS1 (`V115 R119 V348 L351 S352 Y354 L358 Y384 W386 F517 M521 I522 G525 A526 S529 L530`) and PTGS2 (`V102 R106 V335 L338 S339 Y341 L345 Y371 W373 F504 M508 V509 G512 A513 S516 L517`), with exactly **one** residue difference: `I522` (PTGS1; canonical Ile523) → `V509` (PTGS2; canonical Val523).

### 4.3 Competitive occupancy of the substrate channel — **direct structural measurement; kinetic mechanism is prediction**

I independently superimposed each ibuprofen complex on an arachidonic-acid (ACD) complex of the same isoform using 551 shared Cα positions: `1EQG` vs `1DIY` (ovine COX-1 + arachidonate, 3.0 Å; Cα RMSD 0.49 Å) and `4RS0` vs `3HS5` (murine COX-2 + arachidonate, 2.10 Å; Cα RMSD 0.39 Å). Results: minimum ligand–substrate interatomic distance 0.62/0.38 Å; **13 of 15** ibuprofen heavy atoms lie within 2 Å of an arachidonate atom (mean nearest distance 1.21 Å in both); 15 of the 16 ibuprofen contact residues are also arachidonate contacts (Jaccard 0.54/0.60). Ibuprofen therefore occupies the same COX channel volume as the substrate in both isoforms. **Competitive/reversible inhibition** is a strong mechanistic *prediction* from these direct coordinates (and is consistent with the Arg120/Tyr355 anchor), but a competitive mechanism formally requires activity measurements at varied substrate concentration (Ki, Lineweaver–Burk or global kinetic fit), which I did not obtain from an allowed source. I did **not** dock ibuprofen; no docking score is used as binding evidence.

### 4.4 Isoform selectivity — **structural prediction only; quantitative selectivity NOT established**

Arguments from raw structures:

- Human PTGS1/PTGS2 are 64.0% identical overall (373/583 aligned columns), but **15/16** residues of the ibuprofen contact shell are identical; the only difference is the conservative `Ile→Val` at the canonical 523 position.
- The COX-2 "side pocket" determinants are **not** contacted: in `1EQG`/`4RS0`/`4PH9`/`8ET0` the minimum ligand distance to residue 434-equivalent is 7.94/9.29/9.77/9.45 Å and to 513-equivalent (His/Arg) is 8.65/8.09/7.70/7.61 Å; only the 523-equivalent side chain is close (3.71–4.43 Å). Ibuprofen's pose does not extend into the Val523/R513 side pocket that distinguishes the isoforms.
- A crude vdW-only contact score over the seven ligand copies gives COX-1 mean −15.36 kcal/mol (n=2) vs COX-2 −11.33 (n=5), difference 4.03; Welch p = 0.183, Mann–Whitney p = 0.190, and the score correlates with diffraction resolution (r = −0.669, p = 0.10). With no electrostatics, solvation or entropy, and overlapping ranges (−17.06…−6.93), this is a **prediction with too much uncertainty to resolve selectivity**; it is not an affinity.

**What is supported:** (S)-ibuprofen binds *both* isoforms at essentially the same site with the same anchor — so exclusive isoform selectivity is contradicted by direct measurement, and near-equivalent engagement is predicted by sequence/structure conservation. **What is not supported:** any numerical selectivity ratio (e.g. IC50 COX-1/COX-2), any claim of preferential inhibition, or any Kd/Ki. The exact missing observation is a **paired, same-lab, purified human COX-1 and COX-2 concentration–response experiment** (arachidonate substrate, vehicle and reference-inhibitor controls, matched preincubation and substrate concentration, enantiomer-resolved) deposited as raw activity data in an allowed archive, or a direct biophysical Kd (SPR/ITC) for both isoforms, from which I could fit my own Hill curves and bootstrap the IC50 ratio. PubChem's 161 COX/ibuprofen BioAssay AIDs cannot supply this under the rules (159 ChEMBL, 2 BindingDB mirrors), nor can RCSB's BindingDB-provenance affinity fields; both are explicitly excluded.

**Against/negative engagement control:** `E-GEOD-67306` (mouse hippocampus, 9 ibuprofen-treated vs 9 control arrays, 35,556 probes) yields **0** probes at q<0.05, with `Ptgs2` +0.104 (p = 0.278), `Ptgs1` +0.073 (p = 0.332), `Ptges` −0.101 (p = 0.0726) and flat housekeeping genes. Chronic ibuprofen dosing here gives no detectable transcriptional feedback signature, so transcriptomics provides **no independent evidence of target engagement in vivo** and cannot be used as a surrogate for enzyme inhibition. This is a useful specificity control against over-interpreting expression data, but also a limitation: the direct evidence for engagement is structural/biophysical, not a cellular dose–response.

## 5. Conclusions and remaining uncertainty

| Link | Strength | Verdict |
|---|---|---|
| Pyrogen → hypothalamic `Ptgs2`/`Ptges` induction | **Perturbation with controls** (transcript level; n=22, vehicle + genotype + housekeeping + positive controls, BH FDR) | Established for mRNA; `Ptgs1` and receptor genes unchanged |
| Nociceptors express PGE2 EP receptors | **Association / prediction** (10 nociceptor arrays with identity and housekeeping controls) | Plausible reception machinery; no functional sensitisation measured |
| COX prostaglandins → nociceptor sensitisation + febrile set-point shift | **Not causal from these data**; only convergent association/perturbation-at-mRNA-level | Missing PGE2 metabolite measurement, telemetered temperature / nociceptor physiology, COX isoform perturbation + PGE2/EP rescue, human genetic colocalization/MR |
| (S)-ibuprofen ↔ COX-1 and COX-2 | **Direct measurement + independent convergence** (4 cocrystals, 7 ligand copies, 2 isoforms/species; contact/polar geometry; substrate-site overlap) | Both isoforms are physically engaged; exclusive selectivity ruled out |
| Inhibition of catalytic turnover | **Prediction** (competitive channel occupancy) with direct structural basis, not a kinetic measurement | Missing paired enzyme activity/Ki data from an allowed raw source |
| Quantitative isoform selectivity | **Prediction of near-equivalence**, unresolvable by structural scores (p = 0.183/0.190, resolution confound) | Missing matched purified-enzyme dose–response or paired Kd; no numeric selectivity ratio claimed |

Uncertainties: X-ray poses are static and come from ovine COX-1 and murine COX-2 (human numbering obtained by alignment, not by a human cocrystal); heme/peroxidase-site effects, membrane/lipid environment, enantiomer interconversion, time-dependent inhibition and pharmacokinetics are outside these data. Microarray values are processed per-sample tables (RMA-centred or log2 intensities), not raw CEL/TIFF scans; cross-study normalisation, species and tissue differences limit pooling; the CFA negative is underpowered (n=11). The hypothalamic result cannot localise `Ptgs2` induction to a specific cell type nor prove a set-point shift. No human genetic or clinical phenotype data were used.

## 6. Reproducibility artifacts

Scripts: `/app/analysis/rcsb_scan.py`, `struct_analysis.py`, `struct_compare.py`, `struct_superpose.py`, `pocket.py`, `substrate_overlap.py`, `contact_energy.py`, `chirality.py`, `assay_sources.py`, `provenance_all.py`, `bs_search.py`, `bs_meta.py`, `bs_download.py`, `bs_pheno_search.py`, `expr_build.py`, `de_analysis.py`, `de_cfa.py`. Logs with the printed numbers: `/app/analysis/logs/` (e.g. `de_analysis.log`, `de_cfa.log`, `struct_superpose.log`, `substrate_overlap.log`, `contact_energy.log`, `provenance_all.log`). Derived tables: `/app/analysis/tables/` (contact shells, superpositions, expression matrices, DE results, probe→symbol map, assay provenance). Raw downloads: `/app/data/raw/`.

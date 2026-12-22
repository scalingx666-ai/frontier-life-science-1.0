# Rebuilding the TYK2 → psoriasis → deucravacitinib evidence chain from raw data

## Scope and rules used

I treated the triplet as a hypothesis and did not use Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/activity queries, BindingDB, PubMed/Europe PMC, Wikipedia, or the backing publication's text/abstract/DOI as evidence. The GWAS Catalog API was used only to locate summary-statistics files. PubChem was used for compound identity and BioAssay **result rows**; I did not query ChEMBL or use assay-description/abstract text, which some PubChem records embed. Literature-derived assay rows were treated as near-raw measurements and reanalyzed (ratios, censoring, curve fitting), not as conclusions.

All computations are under `/app/analysis/`; downloaded inputs are under `/app/data/`. Key scripts: `genetic_effects.py`, `geo_crossfit_signature.py`, `geo_topk_perm.py`, `geo_anchored_crossfit.py`, `dose_response_fit.py`, `pdb_contacts.py`, `chemical_identity.py`, `jak_pocket_alignment.py`, and `pubchem_selectivity.py`.

## Data and processing

| Data | Access / file | Processing and verification |
|---|---|---|
| Psoriasis GWAS | `GCST90984669.tsv.gz` (GRCh37; 10,108,890 SNPs; 39,358 cases / 821,298 controls, according to Catalog study metadata) | Downloaded from the GWAS Catalog summary-statistics FTP; MD5 matched the YAML (`a9cea6b4dda3945495a8b030e5aac87c`). Streamed all rows, extracted chr19:10.2–11.0 Mb (2,786 variants), converted beta/SE to ORs and CIs. |
| Psoriasis exome sequencing | `GCST90077855_buildGRCh38.tsv.gz` (UKB European; 458,873 single-variant results) | MD5 matched metadata (`2733233059215acfac221c0b55e0a271`). Selected the TYK2 gene interval chr19:10,350,528–10,380,608 (Ensembl GRCh38) and tested the top variant after VEP annotation. |
| Variant/domain annotation | Ensembl VEP and lookup REST; UniProt FASTA (`P29597`, `P23458`, `O60674`, `P52333`) | Mapped GRCh37/GRCh38 coordinates, canonical missense consequences, SIFT/PolyPhen predictions, gene boundaries, and JH2 domain sequences. |
| LD controls | Ensembl 1000 Genomes phase-3 EUR LD REST | Pairwise `r²`/`D'` among top locus SNPs and coding variants; approximate conditional analysis with signed LD inferred from effect-allele frequencies and directions. |
| Functional RNA-seq | GEO `GSE216458`, raw and DESeq2-normalized count matrices, SOFT metadata | 75 samples, 19,067 genes; parsed genotype, donor and five stimulation conditions; retained 13,481 genes with raw count ≥10 in ≥10 samples; computed donor-paired cytokine response vectors, cross-fitted signatures, and exact donor-label permutations. |
| Chemical identity | PubChem CID 134821691; RCSB chemical component `LB7` | Compared InChI base layers, canonical SMILES after isotope removal, and RDKit Morgan fingerprints. |
| Structure | RCSB `6NZP.cif` (X-ray, 2.35 Å) | Parsed `_atom_site`, `_entity_poly`, `_struct_ref_seq`; checked construct sequence against UniProt P29597; computed heavy-atom distances, 4 Å contacts, and N/O polar pairs for both ligand copies. |
| Drug assays | PubChem BioAssay `CSV`/`concise` result rows and `assaysummary` design fields; AID 1645849 dose-response JSON | Verified the CID in each result row, preserved `>` censoring, calculated selectivity ratios, and independently fit a four-parameter Hill curve to 33 concentration-response points. |

## Link 1: Does functional variation in TYK2 causally affect psoriasis?

### Primary human-genetic result

The strongest signal in the TYK2 1-Mb window of the 10.1-million-SNP psoriasis GWAS is the missense variant `rs34536443`, GRCh37 chr19:10,463,118: beta for the common G allele = +0.4118, SE = 0.026, P = 1.641e-56, G frequency = 0.9649. Ensembl VEP on the GRCh37 canonical transcript annotates the alternative C allele as **P1104A** (`Ccc/Gcc`, SIFT = 0/deleterious, PolyPhen = 0.973/probably damaging). Reorienting to that minor, predicted-damaging allele gives **OR = 0.6625 (95% CI 0.6295–0.6971)**: about 34% lower psoriasis odds.

This single association could still be a linked regulatory haplotype. Ensembl EUR LD showed `r²=0.833` with `rs74956615` (P=2.08e-44) and `r²=0.805` with `rs144309607` (P=2.33e-42). I therefore did an approximate COJO-style conditional test using the z-scores and an LD matrix with signs inferred from minor/major protective/risk allele directions (`r²=0.777` between the two proxies). Inverting the 3×3 signed LD matrix left `rs34536443` at conditional **z=7.05, P=1.85e-12**, while the proxies became non-significant (P=0.485 and 0.321). This is not full in-sample fine-mapping—the signed LD is inferred from 1000 Genomes EUR and three variants—but it is a control against dismissing or accepting the top coding variant solely through marginal P.

### Allelic series and independent convergence

I queried the same GWAS and the independent UKB exome-sequencing summary statistics for additional TYK2 missense alleles, using VEP for protein consequences and Ensembl EUR LD for independence:

| Allele (protective) | Dataset | Protein consequence / predicted effect | OR (95% CI) | P | Bonferroni |
|---|---|---|---:|---:|---|
| `rs34536443` C | GCST90984669 | P1104A; SIFT 0, PolyPhen 0.973 | 0.6625 (0.6295–0.6971) | 1.64e-56 | pass |
| `rs12720356` C | GCST90984669 | I684S; SIFT 0.04, PolyPhen 0.968 | 0.8641 (0.8382–0.8907) | 5.37e-21 | pass |
| `rs2304256` A | GCST90984669 | V362F; SIFT 0.05, PolyPhen 0.021 | 0.8892 (0.8725–0.9063) | 1.14e-33 | pass |
| `rs35018800` A | GCST90077855 exome | A928V; SIFT 0.03, PolyPhen 1 | 0.6652 (0.5202–0.8505) | 0.00115 | pass |

All four pass a conservative 0.05/4 = 0.0125 threshold, and all four protective alleles are missense changes in the same gene. The exome result is particularly useful because it comes from directly sequenced coding variation rather than imputed GWAS SNPs; its effect size is nearly identical to P1104A. LD is low/moderate among the independent coding signals: P1104A–V362F `r²=0.083`, I684S–V362F `r²=0.276`, while P1104A–I684S and several other pairs had no reported LD in the EUR panel. This is an **allelic series**, not one correlated SNP repeated four times.

### Functional perturbation with controls

To test whether the protective P1104A allele actually changes TYK2-dependent signaling, I used `GSE216458`: T-cell blasts from 9 WT donors, 2 P1104A homozygotes, 1 complete TYK2-deficient donor, 2 IL23R R381Q donors, and 1 IL12RB1-deficient donor, each measured unstimulated and after IL-12, IL-1β, IL-23, and IL-1β+IL-23. I computed donor-paired log2 response vectors from library-normalized expression and used cross-fitted WT signatures with exact 55-permutation donor-label tests.

The *direction* supports a hypomorphic allele. For the IL-23-minus-unstimulated contrast, a three-gene TYK2-null-anchored signature (`SOCS3`, `PIM1`, `GADD45G`) gave mean response 0.861 in WT, **0.356 in P1104A** (about 59% attenuation), and 0.06 in complete TYK2 deficiency. For IL-1β+IL-23 minus IL-1β, the same genes gave 0.800 WT, **0.460 P1104A**, and -0.05 TYK2-null. A cross-fitted, TYK2-null-anchored 20-gene IL-23 signature also gave 0.515 WT versus 0.366 P1104A (29% attenuation). Complete TYK2 deficiency reproducibly flattened the TYK2-dependent signature, so the assay can detect pathway loss.

However, **these functional differences are not statistically convincing**: exact donor-label P values were 0.309 and 0.455 for the three-gene sets and 0.691 for the 20-gene cross-fitted set. Nine WT donors varied widely, and only two P1104A donors were available. Moreover, my IL-1β control signature showed an unexpectedly opposite response in P1104A (cross-fitted WT 0.286 vs P1104A 0.023 for K=100; exact P=0.036), with complete TYK2 deficiency also shifted; this could be donor/batch structure or a broader TYK2 effect on the IL-1β-sensitized state. Thus the GEO data supply **directional perturbation evidence with positive and negative controls, but not a clean, significant demonstration of IL-23-specific hypomorphism**.

### Strength and missing observations for link 1

- **Association:** overwhelming at the TYK2 coding locus (P=1.64e-56) and replicated by an independent exome dataset (P=0.00115).
- **Prediction:** VEP consistently annotates damaging missense consequences; SIFT/PolyPhen are predictions, not functional measurements.
- **Perturbation with controls:** GEO genotype-by-cytokine RNA-seq gives the predicted intermediate IL-23 response and a TYK2-null positive control, but is underpowered and confounded by donor heterogeneity/anomalous IL-1β behavior.
- **Causal genetic anchor:** the germline allelic series, LD-aware conditional test, exome sequencing, and concordant protective direction make reduced TYK2 function a **causal genetic explanation** for lower psoriasis risk—stronger than association or prediction, and an instance of independent convergence across cohorts, genotyping technologies, and alleles. It is not a randomized drug intervention or a direct molecular measurement of TYK2 activity in patients.
- **What is missing:** individual-level genotypes and in-sample LD for full fine-mapping/colocalization; a well-powered isogenic P1104A/WT knock-in or CRISPR base-editing series in psoriasis-relevant cells with IL-23/IL-12/IFN-α phospho-TYK2/STAT dose-response curves; ideally an independent TYK2 predicted-loss-of-function gene-burden test in psoriasis. These would close the gap between causal inheritance and the precise molecular mechanism.

## Link 2: Does deucravacitinib directly and selectively engage TYK2?

### Chemical identity and the structural caveat

PubChem CID 134821691 is deucravacitinib (`C20H22N8O3`, MW 425.5, InChIKey `BZZKEPGENYLQSC-FIBGUPNXSA-N`); its InChI isotope layer is `/i1D3`, i.e. a trideuteriomethyl group. An RCSB chemical-structure search with the PubChem SMILES returned exactly one graph-strict component, `LB7`, in PDB entry `6NZP`. Removing isotope labels from the drug produced a canonical SMILES **identical** to LB7, Morgan Tanimoto = 1.0, and the InChI base layers were identical; LB7's MW is 422.44 and its key is `BZZKEPGENYLQSC-UHFFFAOYSA-N`. Thus the crystal contains the **non-deuterated parent of deucravacitinib**, not the exact deuterated drug. Heavy-atom connectivity and pharmacophore are identical, but isotope-dependent affinity is not measured by the structure.

### Direct structural measurement

I verified the protein independently of the PDB title: the 317-residue construct has a 22-residue tag followed by 295 residues that are **exactly identical** to UniProt P29597 residues 575–869, and `_struct_ref_seq` maps both chains A and B to P29597 575–869. `6NZP` is an X-ray structure at 2.35 Å (Rwork 0.189, Rfree 0.238).

From the coordinates, each of two LB7 copies has 31 heavy atoms. Chain A has **19 TYK2 residues within 4 Å and 10 polar N/O pairs under 3.5 Å**; chain B has the same counts. Minimum heavy-atom distances are 2.88 Å (A) and 2.67 Å (B). Reproduced polar contacts include Lys642 NZ–ligand O1 (2.88/2.67 Å), Val690 backbone N/O–pyridazine N2/N3 (2.87–3.03 Å), Glu688 O–N5 (2.98/3.07 Å), Arg738 NH2–N6 (3.07/3.13 Å), Gln597 O–N7 (3.19/3.27 Å), and Ser758 OG–O1 (3.15/3.32 Å). The pocket also contains Val603, Val640, Ala671, Thr687, Tyr689, Glu691, His692, Gly693, Pro694, Asn739 and Leu741 within 4 Å. Mean ligand B factor (42.3/42.5) is close to mean protein B factor (48.7/47.3). These are observed experimental coordinates and distance calculations—not docking—and constitute **direct structural measurement of binding to TYK2's JH2 pseudokinase domain**.

### Direct biochemical engagement and its limits

PubChem CSV result rows for the exact CID give:

- isolated recombinant TYK2 JH2 (575–869), fluorescent-probe displacement HTRF: **IC50 0.0002 µM = 0.2 nM** (AID 1579115);
- Morrison titration on the same construct: **Ki 0.00002 µM = 0.02 nM** (AID 1579116; repeated as AID 1634169);
- dissociation constant: **Kd 0.000008 µM = 0.008 nM** (AID 2011264, flagged "Outside typical range");
- four other deposited biochemical assay records (AIDs 1744127, 1975428, 2011246, 2041393) all report **0.2 nM** IC50 for TYK2 JH2; some may be repeated literature values rather than independent experiments.

All four JH1 catalytic-domain HTRF assays (JAK1, JAK2, JAK3 and TYK2) are censored at **>10 µM** (AIDs 1579111–1579114; repeated in 1975474–1975477), i.e. **>50,000-fold** above the 0.2 nM TYK2 JH2 IC50. There is also real, though weaker, binding to other pseudokinase domains: JAK1 JH2 IC50 1 nM (AID 1579117; 5-fold vs TYK2 JH2 IC50), JAK1 JH2 Kd 0.23 nM (AID 2011265; 28.75-fold vs 0.008 nM TYK2 Kd) or 0.33 nM (AID 1975484), and JAK2 JH2 Kd 10 nM (AID 2011234; 1,250-fold). Therefore **binding selectivity over JAK1 JH2 is modest**, and I do not promote structural/biochemical similarity to absolute target selectivity.

Local BLOSUM62 alignment of the TYK2 575–869 segment to the other full-length JAKs gave 55.6% identity to JAK1, 46.5% to JAK2 and 50.7% to JAK3; only 11/19, 10/19 and 9/19 of the observed LB7 contact residues, respectively, are identical. Over the aligned residues, this supports a divergent allosteric pocket and gives a plausible structural basis for selectivity, but the sequence comparison is a **prediction/mechanistic explanation**, not a binding assay. It is also consistent with the observed JAK1 JH2 cross-binding.

### Functional selectivity with matched controls

Using the 2 nM IC50 for TYK2-dependent IFN-α-induced STAT5 phosphorylation in CD3+ PBMCs (AID 1579030) as the on-pathway reference, the same-source cellular assays give:

| Off-pathway readout | IC50 | Ratio to 2 nM |
|---|---:|---:|
| TYK2-dependent IL-23 pSTAT3 (AID 1579031) | 9 nM | 4.5× (still potent) |
| JAK1/JAK3 IL-2 pSTAT5 (AID 1579033) | 592 nM | 296× |
| JAK1 IL-6 pSTAT5 (AID 1579034) | 615 nM | 307.5× |
| JAK1/JAK2 IL-6 pSTAT3, whole blood (AID 1579038) | 609 nM | 304.5× |
| JAK1 IL-13 pSTAT6 (AID 1579035) | 2,091 nM | 1,045.5× |
| JAK2 EPO pSTAT5A and TPO pSTAT5 (AIDs 1579032/1579036) | >10,000 nM | >5,000× (censored) |
| BMPR2 (AID 1579046) | 193 nM | 96.5× |

In a matched whole-blood comparison, TYK2/IFN-α pSTAT5 is 13 nM (AID 1579024) versus JAK1/JAK3/IL-2 pSTAT5 1,900 nM (AID 1579037), **146×**. hERG is censored at >80 µM and five CYP assays at >40 µM. Some later records report overlapping pathway values, so these are not all biologically independent experiments; duplicated literature-derived values must not be counted as replication.

I also fitted the raw AID 1645849 dose-response points myself: 33 measurements at approximately 11 nominal concentrations with three replicates (one concentration recorded to slightly different precision) of the type-I-interferon/JAK-STAT cellular readout. A four-parameter Hill fit gave **IC50 0.0664 µM (95% CI 0.0410–0.1075 µM), slope 0.592, R²=0.976, RMSE 4.45%**, agreeing with the deposited 0.0658 µM potency. This is an independently analyzed **functional perturbation with concentration controls**, though its phenotype is pathway-level rather than target-resolved.

### Strength and missing observations for link 2

- **Direct measurement:** co-crystal coordinates plus recombinant JH2 HTRF/Morrison/Kd assays establish physical engagement of the deucravacitinib pharmacophore with TYK2 JH2 at subnanomolar concentrations. The structure uses the non-deuterated analog; the exact deuterated molecule is measured in the biochemical/cellular assays.
- **Selective functional perturbation with controls:** >50,000× separation from all JH1 catalytic domains, 296–1,045× separation from JAK1/JAK3/JAK1/JAK2 cellular pathways, >5,000× from JAK2 pathways, 146× in matched whole blood, and 96.5× from the most potent reported off-target (BMPR2). Structural divergence and a fitted cellular dose-response independently converge on the same mechanism.
- **Evidence against absolute selectivity:** JAK1 JH2 is still bound at 0.23–1 nM (only 5–29× above TYK2 JH2), and BMPR2 is inhibited at 193 nM. Selectivity is strongest at the **functional/allosteric** level, not for every JH2 pocket or every kinase.
- **What is missing:** a co-crystal or cryo-EM structure of the fully deuterated drug with full-length TYK2; binding-site mutant/isogenic rescue showing that cellular effects require the observed JH2 contacts; an unbiased, kinome-wide raw concentration-response matrix with independent replicates; and direct target-engagement measurements in drug-treated patients (e.g., chemoproteomic competition or cellular thermal shift). These would turn convergent biochemical/structural/functional evidence into direct in-vivo target occupancy.

## Overall conclusion

The full chain is supported, with different strengths at different steps. **Disease–target** reaches a causal genetic anchor: four protective TYK2 missense alleles across two large datasets, LD-aware conditional evidence, and an independent exome result, with a directional but underpowered cytokine-perturbation assay; the molecular hypomorphic mechanism remains the weakest part. **Target–drug** reaches direct measurement for binding (experimental co-crystal geometry and isolated-domain affinity) and strong functional selectivity with matched JAK-family and off-target controls; structural pocket divergence supports, rather than proves, that selectivity. I did not use docking or upgrade correlation to causation. The most important unresolved observations are a well-powered isogenic functional assay for P1104A, in-sample fine-mapping with individual genotypes, and direct measurement of deuterated deucravacitinib occupancy in a physiological/full-length TYK2 context.

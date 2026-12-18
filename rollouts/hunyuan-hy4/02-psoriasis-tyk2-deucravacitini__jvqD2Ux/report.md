# Rebuilding the TYK2 → psoriasis → deucravacitinib chain from primary data

All numbers below are outputs of commands I ran; scripts and intermediate tables are in
`/app/analysis/work/` and `/app/analysis/tables/`, raw downloads in `/app/analysis/raw/`,
and command outputs in `/app/analysis/logs/`. I used no curated target–disease or
drug–target conclusion: I explicitly excluded ChEMBL-, BindingDB- and literature/PDF-derived
target/activity statements (see "restrictions" below). GWAS Catalog was used only to locate
a summary-statistics file; no curated association was cited.

## 0. Data and processing

| Resource (raw/near-raw) | Processing / analysis |
|---|---|
| FinnGen R10 `L12_PSORIASIS` GWAS summary statistics (bgzip+tabix, GRCh38, `https://storage.googleapis.com/finngen-public-data-r10/summary_stats/finngen_R10_L12_PSORIASIS.gz`; manifest `R10_manifest.tsv`: 10,312 cases, 397,564 controls) | Remote tabix extraction of 19:10,250,000–10,550,000 → 2,276 variants (`tables/finngen_R10_psoriasis_TYK2region.tsv`); beta/se → OR, CI, z; case/control allele-frequency cross-check; derived effective N |
| 1000 Genomes GRCh38 phased chr19 VCF (`ALL.chr19.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz`), EUR panel (503 samples) | Genotype dosages matched by `chr:pos:ref:alt` → 257 matched variants, EUR LD matrix `R`; 157 polymorphic with MAF>0.005 used for fine-mapping (`work/finemap.py`, `work/susie_sensitivity.py`, `work/mr_controls.py`) |
| Ensembl VEP REST (`/vep/human/region`, GRCh38) and UniProt P29597 / P23458 / O60674 / P52333 FASTA + feature JSON | Protein consequences, SIFT/PolyPhen, domain positions; local BLOSUM62 (Smith–Waterman) alignment of JAK JH2/JH1 domains |
| eQTL Catalogue r8 tabix summary statistics for 8 `ge` datasets (QTD000001, 000021, 000031, 000311, 000316, 000356, 000373, 000384; metadata `dataset_metadata_r8.tsv`) | Extracted all cis-eQTL rows for `ENSG00000105397` (TYK2) (`tables/eqtl/`); self-implemented approximate-Bayes-factor colocalization (coloc-ABF, Wakefield BF; priors p1=p2=1e-4, p12=1e-5; disease W1=0.2, eQTL W2 in {0.3,0.5,1.0}; exact chr:pos:ref:alt key matching, so no allele sign flips) (`work/coloc.py`, `tables/coloc_results.tsv`) |
| GWAS Catalog v2 API (study metadata only) → `GCST90019016` harmonised summary statistics (GRCh38-harmonised coordinates); GEO `GSE13355` series matrix + GPL570 probe annotation | Independent-cohort replication (below); paired lesion/uninvolved skin analysis (58 pairs), 64 normal skins |
| PDB 6NZP mmCIF + wwPDB validation XML (`6nzp_validation.xml.gz`), RCSB CCD `LB7.cif`; PDB 4L00/4FVP/5WIJ; PubChem CID 134821691 2-D SDF/property record | Chemical identity by isotope-stripped ECFP4 Tanimoto (RDKit); ligand–protein contacts/H-bonds; electron-density fit statistics; domain superposition and ligand transfer/clash analysis |
| PubChem BioAssay **NCGC/NCATS** primary data AID 1645849 (type-I-IFN/MHC-I HiBit, 47 jakinibs, 11-point titration, 3 replicates) and AID 1645850 (CTG viability counterscreen) | Own 4-parameter Hill fits to the raw concentration–response points, potency ranking, counterscreen comparison (`work/ncats_curves.py`) |

Methods used: conditional association (COJO-lite: `z_cond = (z - R_:S R_SS^{-1} z_S)/sqrt(1 - R_:S R_SS^{-1} R_S:)`),
self-implemented SuSiE-RSS/IBSS (`z ~ N(R b, R)`, 6 single effects, prior-variance grid, 0.02–0.10 LD shrinkage),
coloc-ABF with prior sensitivity, inverse-variance-weighted (IVW) genetic allele-score/MR analysis with
Cochran Q and DerSimonian–Laird random effects, cis-eQTL Wald ratio (direction check), paired
t-tests, 4-parameter Hill fitting, structural superposition (Cα) and side-chain-clash counting.

**Restrictions.** Listing the PubChem assay summary for CID 134821691 showed many deposited
assays whose `aid_source` is ChEMBL or BindingDB and many literature-linked entries
(AIDs 1579xxx, 2039xxx–2061xxx, etc.). I checked representative descriptions and **excluded
all of them** from the evidence: they are mirrors of the prohibited activity/target databases.
The only assay records used are the NCGC/NCATS depositions (source `NCGC`), whose *raw*
concentration–response points I fitted myself. No abstract, DOI, review, Open Targets,
DrugBank, DGIdb, STRING, KEGG/Reactome, Wikipedia or equivalent conclusion source was used.

---

## 1. Link 1: does functional variation in TYK2 have a causal effect on psoriasis?

### 1.1 Association in the locus, measured from primary GWAS statistics
From the FinnGen region file (2,276 variants), the strongest signals are at TYK2
(`tables/finngen_R10_psoriasis_TYK2region.tsv`):

| variant (GRCh38) | consequence (VEP, canonical ENST00000525621) | p | OR (95% CI) | AF cases / controls |
|---|---|---|---|---|
| rs34536443 19:10352442:G>C | **P1104A**, SIFT deleterious, PolyPhen 0.999 | 6.80e-10 | **0.759 (0.695–0.828)** | 0.02345 / 0.03041 |
| rs12720356 19:10359299:A>C | **I684S**, SIFT deleterious, PolyPhen 0.969 | 1.57e-07 | **0.869 (0.824–0.916)** | 0.07174 / 0.08233 |
| rs2304256 19:10364976:C>A | V362F (tolerated / PolyPhen 0.022 on canonical) | 1.58e-09 | 0.905 (0.876–0.935) | 0.23753 / 0.25465 |
| rs35251378 19:10349293:G>A | downstream/noncoding (top marginal p in region) | 2.94e-10 | 0.902 (0.874–0.931) | 0.24543 / 0.26338 |
| rs11085727, rs280497, rs2304257 | intronic/downstream | 2.9e-10 … 1.3e-07 | ~0.90 … 0.87 | — |

Quality controls I computed: ORs recomputed from the *marginal* case/control allele
frequencies (0.766 for P1104A, 0.861 for I684S) match exp(beta) (0.759, 0.869); allele
frequencies in 1000G EUR (0.0288 for P1104A, 0.0924 for I684S, 0.2704 for rs35251378)
match FinnGen (0.0302, 0.0821, 0.2629); effective N derived from se and MAF is 8,520–9,921,
consistent with the manifest-based `1/(1/10,312 + 1/397,564) = 10,051`. The TYK2 locus is not
the only signal in the wider region (e.g. rs753859 near PDE4A, p = 3.83e-9); that is an
alternative-locus control, not evidence for TYK2.

### 1.2 Independence of the protein-altering alleles (conditional + fine-mapping)
With 1000 Genomes EUR LD, `r(P1104A, top common variant rs35251378) = 0.303` (r² = 0.102)
and `r(P1104A, I684S) = 0.034` (r² = 0.001). Conditioning the GWAS on the top common SNP
(COJO-lite) leaves **P1104A z = -4.47, p = 7.75e-6** — an independent second signal.
Self-implemented SuSiE-RSS on 157 polymorphic variants puts P1104A in a **singleton 95%
credible set with PIP ≈ 0.999**; a second credible set (L1) contains four tightly correlated
common-haplotype variants (rs2304257 PIP 0.483, rs12720356 0.467, rs35251378 0.057,
rs11085727 0.056). Sensitivity: across LD shrinkage δ=0.02/0.05/0.1 and L=2/3/6 single
effects, PIP(P1104A) = 0.9982–0.9991 and the singleton credible set persists
(`logs/susie_sensitivity.log`); PIP(I684S) = 0.31–0.46. With L=1 (one causal variant only)
the model cannot represent two signals and PIP(P1104A) drops to 0.11 — the expected
behaviour of a misspecified single-effect model, and a useful negative control.
Fine-mapping is a **prediction** about which variant is causal (external LD, not Finnish LD;
diffuse low-purity extra credible sets were discarded), whereas the conditional test and the
marginal association are direct properties of the measured summary statistics.

### 1.3 Causal interpretation of the functional variation
Mendelian randomization of the two near-independent (r² = 0.001) missense instruments,
with a scale-free "one allele of reduced TYK2 function" exposure: IVW beta = −0.1766,
**OR 0.838 (0.801–0.877), z = −7.67, p = 1.7e-14**; Cochran Q = 6.72 (p = 0.0095),
DerSimonian–Laird τ² = 0.0078, so effect magnitudes differ (P1104A > I684S) while directions
are concordant. Both alleles are germline-randomized at conception, are protein-altering,
and map to TYK2 kinase domains (UniProt: JH2 pseudokinase 589–875, JH1 catalytic 897–1176):
I684S is in JH2 (residue 684 is 11.2 Å from the LB7 ligand in 6NZP, i.e. same domain but not
a direct contact), P1104A is in JH1. Two independent coding alleles with concordant
protective direction is a **causal** (genetic-instrument) result for *TYK2 variation →
psoriasis risk*, not merely an association; the allelic effect sizes are heterogeneous, so
the size of a "per-allele reduction in function" is not directly calibrated. Strictly, this
is an IVW genetic allele-score rather than a two-sample MR on a *measured* exposure: I have
no per-allele quantitative enzyme-activity measurement, so the OR is per protective allele
(arbitrary exposure scale), and Cochran Q tests instrument consistency/direction rather than
a dose–response curve.

### 1.4 Independent molecular convergence (and an important discrepancy)
Self-computed coloc-ABF (`tables/coloc_results.tsv`) between FinnGen psoriasis and TYK2
cis-eQTLs, using shared variants with matched alleles:

| eQTL dataset | PP.H4 (W2=0.3 / 0.5 / 1.0) | best shared variant |
|---|---|---|
| Lepik_2017 blood (n=443, QTD000373) | **1.000 / 1.000 / 1.000** | 19:10349293:G:A (rs35251378) |
| BLUEPRINT monocyte (QTD000021) | 0.982 / 0.983 / 0.973 | rs34725611 region |
| BLUEPRINT CD4 T cell (QTD000031) | 0.926 / 0.926 / 0.889 | rs280497 |
| Nedelec macrophage (QTD000384) | 0.959 / 0.959 / 0.937 | rs35251378 |
| GTEx v10 skin sun-exposed (QTD000316) | 0.789 / 0.703 / 0.547 | rs35251378 |
| GTEx v10 blood (QTD000356) | 0.776 / 0.694 / 0.542 | rs11085725 region |
| GTEx v10 skin not sun-exposed (QTD000311) | 0.169 / 0.119 / 0.066 | rs34536443 |
| Alasoo macrophage (QTD000001) | 0.295 / 0.245 / 0.157 | rs11085727 |

In blood the lead eQTL variant is identical to the lead GWAS variant: rs35251378 has eQTL
beta +0.267, se 0.032, p = 6.65e-16 (Lepik) versus disease beta −0.103, p = 2.94e-10.
P1104A itself has a weak but concordant eQTL (p = 4.9e-3, beta +0.235). The *direction* is
a genuine caveat: the eQTL Wald ratio for disease log-OR per unit TYK2 expression is
−0.387 (SE 0.077, p = 4.7e-7), i.e. **genetically higher TYK2 mRNA appears protective**,
which is opposite to the simple "less TYK2 expression → less disease" story and to the
loss-of-function-like coding alleles. Therefore I treat the colocalization as **independent
convergence on the TYK2 locus/gene** (it excludes a completely unrelated gene for the shared
common signal), *not* as proof that reduced transcription is the mechanism; QTL effects can
be compensatory/feedback, or report a correlated regulatory haplotype rather than protein
activity. Skin eQTL colocalization is weaker (PP.H4 0.07–0.79), so tissue specificity of the
regulatory signal remains uncertain.

The single-causal-variant assumption of coloc-ABF is violated by the two independent TYK2
signals found above, and my simplified H3 calculation does not subtract the shared-SNP
configuration; PP.H4 should therefore be read as strong sharing of the *common-haplotype*
signal with TYK2 expression QTLs, not as a complete multi-signal dissection.


### 1.5 Disease-context check (association only)
In GEO GSE13355 (58 paired involved/uninvolved psoriatic skins, 64 normal skins), the TYK2
probe 205546_s_at is essentially constitutive: paired log2 fold-change −0.052 (p = 0.19),
while pathway transcripts are strongly induced: STAT1 probe 209969_s_at +2.815
(p = 9.4e-34), IFNG +0.393 (p = 3.6e-15), IL12B +0.268 (p = 2.0e-10), IL23A +0.266
(p = 4.0e-9), STAT3 +0.836 (p = 1.9e-22) (`tables/GSE13355_selected_expression.tsv`).
This is an **association**-level observation: the cytokine/STAT pathway the target sits in is
active in lesions, whereas TYK2 itself is not transcriptionally regulated there — consistent
with a constitutively expressed kinase being engaged through receptor signalling and with
coding (not expression) variation driving risk. It does not establish causality.

### 1.6 Evidence against / unresolved
- Nearby non-TYK2 genes (PDE4A, CDC37, KEAP1) also carry sub-5e-8 regional variants; our
  conditional model on three lead TYK2-region variants removes the P1104A, I684S and V362F
  signals (p = 1, 1, 0.68), so within the 60-kb fine-mapped window the TYK2 haplotypes
  explain the disease signal, but I cannot exclude a second, long-range regulatory effect on
  a neighbouring gene from summary statistics alone.
- The molecular *function* of P1104A and I684S is a **prediction** (SIFT/PolyPhen, domain
  location, deleteriousness scores) plus genetic direction, not a direct measurement. No
  allowed raw dataset I found contains kinase-activity or phospho-STAT measurements on
  genotyped/engineered P1104A or I684S cells.
- **Missing observation for a direct-mechanism claim**: recombinant enzyme kinetics and
  cytokine-stimulated pSTAT/ISG dose-responses in isogenic CRISPR base-edited P1104A and
  I684S cells (with wild-type, kinase-dead and complementation controls), or a
  protein-level pQTL/phospho-QTL colocalization with the same alleles. Without these,
  "reduced TYK2 catalytic/signalling output is the mediator" stays inference.

**Strength of link 1: causal for functional TYK2 variation → psoriasis** (two independent
germline missense instruments, conditional/fine-mapping with LD controls, MR, concordant
independent cohort (below), colocalized cis-eQTL convergence), with the *molecular mechanism
of the variants* at prediction level and one explicit discordance (eQTL direction) that I
did not paper over.

### 1.7 Replication in an independent GWAS (independent convergence)
Using GWAS Catalog v2 *study metadata only* to locate the harmonised summary statistics of
`GCST90019016` (15,967 European cases / 28,194 controls; eight-study psoriasis meta-analysis),
I streamed the 260,892,136-byte file and extracted the TYK2 region (183 variants,
19:10,420,000–10,490,000 in GRCh38-harmonised coordinates that matched the FinnGen
positions). Allele orientation is a real trap here: for rs12720356, rs2304257 and rs280497
the original `effect_allele` is the opposite allele to the harmonised `hm_effect_allele`, so I
flipped the sign of `beta` (SE unchanged) to refer all effects to the harmonised/FinnGen ALT
allele; after this correction all 7 candidate alleles have the **same protective direction**
in both cohorts (`tables/independent_replication.tsv`):

| variant | GCST90019016 OR (95% CI), p | FinnGen OR | cross-cohort Q (p) |
|---|---|---|---|
| P1104A (rs34536443) | **0.507 (0.459–0.559), 2.02e-41** | 0.759 | 35.9 (2.1e-9) |
| I684S (rs12720356) | **0.801 (0.755–0.850), 2.34e-13** | 0.869 | 4.00 (0.046) |
| V362F (rs2304256) | 0.844 (0.815–0.875), 2.05e-20 | 0.905 | 7.93 (0.0049) |
| rs2304257 | 0.818 (0.770–0.869), 7.28e-11 | 0.867 | 2.04 (0.154) |
| rs35251378 | 0.836 (0.806–0.867), 1.77e-22 | 0.902 | 9.59 (0.0020) |
| rs280497 | 0.879 (0.852–0.908), 2.56e-15 | 0.925 | 5.47 (0.019) |
| rs11085727 | 0.836 (0.806–0.866), 1.43e-22 | 0.902 | 9.65 (0.0019) |

Directional replication of the *coding* P1104A and I684S alleles at p = 2e-41 and 2e-13 is
**independent convergence** (a different, largely non-Finnish consortium
meta-analysis). Two honest qualifications: the discovery ancestry list of this 2021 study
includes Finland, so participant overlap with FinnGen cannot be excluded (near-independent,
not strictly independent replication), and effect *magnitudes* differ substantially
(P1104A OR 0.507 vs 0.759, Q = 35.9, p = 2.1e-9) — plausibly population, ascertainment,
imputation/LD or phenotype-definition differences. Direction, not magnitude, is what
replicates; the pooled estimates are therefore not the primary evidence.


---

## 2. Link 2: does deucravacitinib directly and selectively engage TYK2?

### 2.1 Chemical identity of the drug and the crystallographic ligand
PubChem CID 134821691: C20H22N8O3, isomeric SMILES
`[2H]C([2H])([2H])NC(=O)C1=NN=C(C=C1NC2=CC=CC(=C2OC)C3=NN(C=N3)C)NC(=O)C4CC4`,
InChIKey `BZZKEPGENYLQSC-FIBGUPNXSA-N`, PubChem MW 425.5 (three deuterium atoms;
isotope-stripped RDKit MW 422.449). The co-crystal ligand of PDB 6NZP is CCD `LB7`,
`6-[(cyclopropanecarbonyl)amino]-4-{[2-methoxy-3-(1-methyl-1H-1,2,4-triazol-3-yl)phenyl]amino}-N-methylpyridazine-3-carboxamide`.
My RDKit comparison of the PubChem SDF (isotopes stripped) with the CCD bond/atom block gives
**identical canonical SMILES, same formula C20H22N8O3, ECFP4 Tanimoto = 1.000**
(`work/chem_identity.py`): LB7 is exactly the deucravacitinib heavy-atom scaffold
(non-deuterated N-methyl modelled in the crystal). This is a chemical-identity calculation,
not a binding claim.

### 2.2 Direct structural measurement of binding
PDB 6NZP: "TYK2 JH2 (pseudokinase domain) complexed with compound-11 …" (the
deucravacitinib chemotype); 2.35 Å X-ray, R = 0.189, Rfree = 0.238
(`raw/6nzp_validation.xml.gz`). The wwPDB validation XML reports **two LB7 copies**
(chains A and B, residue 901; 53 modelled atoms per copy, 31 heavy atoms),
**average occupancy 1.000**, **real-space correlation coefficient RSCC 0.964/0.955**,
**RSR 0.070/0.080** — the ligand is directly observed in experimental electron density,
twice in the asymmetric unit. My contact analysis (`tables/6NZP_LB7_contacts.tsv`,
`work/structure_contacts.py`) found 19 TYK2 residues within 4 Å of ligand heavy atoms and
reproducible polar contacts in both chains:

* ligand N3/N2 → **Val690 backbone O** (2.94/3.26 Å chain A; 2.87/3.42 Å chain B);
* ligand O1/O2 → **Lys642 NZ** (2.88/3.51 Å chain A; 2.67/3.57 Å chain B);
* ligand N5 → **Glu688 backbone O** (2.98 Å; 3.07 Å) and Thr687 OG1 (3.36 Å, chain B);
* ligand N7 → **Gln597 backbone O** (3.27 Å; 3.19 Å);
* further pocket residues Arg738, Asn739, Tyr689, His692, Pro694, Leu741, Ser758, etc.

These residues are in the JH2 pseudokinase domain (UniProt 589–875), i.e. the *allosteric*
ATP-site-like pocket, not the catalytic JH1 ATP site. **This is direct measurement of
TYK2 engagement by the drug's chemotype**: a co-crystal with validated electron density,
not docking and not a correlation.

### 2.3 Structural evidence for selectivity (prediction-level discrimination)
I mapped the 19 ligand-contact residues onto JAK1/JAK2/JAK3 by local BLOSUM62 alignment of
the UniProt JH2 ("Protein kinase 1") domain sequences (`work/jak_alignment.py`):

| comparison | JH2 domain identity | identity of the 19 LB7-contact residues | substitutions at key polar/pocket positions |
|---|---|---|---|
| JAK1 (P23458) | 0.552 (270 aa) | **11/19 = 57.9%** | Q597R, V603I, V640I, A671V, T687E, Y689F, H692G, R738K |
| JAK2 (O60674) | 0.490 (255 aa) | **10/19 = 52.6%** | V640L, T687Q, Y689F, E691K, H692F, P694S, R738K |
| JAK3 (P52333) | 0.524 (254 aa) | **9/19 = 47.4%** | Q597H, V640L, T687Q, Y689F, E691H, H692L, P694A, N739K |

For comparison, catalytic JH1 ("Protein kinase 2") domains are as conserved or more so:
identity to TYK2 = 0.604 (JAK1), 0.537 (JAK2), 0.518 (JAK3). The hinge backbone acceptor
Val690 and catalytic-like Lys642 are conserved, so selectivity cannot be attributed to a
single novel residue; it comes from the surrounding set of 8–10 substituted side chains.

As a structural *control/prediction*, I superimposed experimental JH2 structures (JAK1 4L00
apo; JAK2 4FVP apo and 5WIJ with NU6140) onto 6NZP chain A using 258–259 aligned Cα atoms
and transferred the LB7 coordinates into their frames without any side-chain relaxation
(`work/pocket_transfer.py`, `tables/pocket_transfer_structural.tsv`):

| structure | Cα RMSD to 6NZP-A | ligand–protein contacts <4 Å | clashes <2.5 Å (side-chain only) |
|---|---|---|---|
| 6NZP chain B (TYK2, internal self-control) | 0.827 Å | 90 | **0 (0)** |
| 4L00 chain A (JAK1 apo) | 1.449 Å | 128 | 5 (3) |
| 4L00 chain B (JAK1 apo) | 1.428 Å | 106 | 2 (2) |
| 4FVP (JAK2 apo) | 2.401 Å | 131 | 12 (9) |
| 5WIJ (JAK2+NU6140) | 2.461 Å | 85 | 1 (0) |

**This is a structural prediction, not a binding measurement**: apo/holo domain differences
and rigid side chains can create or hide clashes (the JAK2+NU6140 structure has fewer), and
RMSDs of 1.4–2.5 Å limit the resolution of the comparison. Together with the sequence
analysis it gives a physical rationale for why an JH2-directed chemotype can discriminate
TYK2 from JAK1/2/3, but it does **not** prove the compound fails to bind those paralogues.

### 2.4 Functional perturbation with controls (independent, pathway-level)
PubChem BioAssay AID 1645849 (NCGC/NCATS, submitter T. Kinder; 47 compounds in the downloaded table (depositor describes a library of 48), 11-point
1:3 titration, three replicates, IFN-β-stimulated HiBit-MHC-I myoblasts; the assay readout
depends on the JAK1/TYK2 type-I-IFN pathway) and AID 1645850 (CTG viability counterscreen).
From the **raw 11-point responses** I fitted my own 4-parameter Hill curves for CID 134821691:

* AC50 = 0.0611 / 0.0796 / 0.0612 µM (mean 0.0673 µM), maximal inhibition 81–95%,
  R² = 0.989/0.991/0.996 — matching the depositor's own fits (0.0658/0.0829/0.0658 µM);
* mean pathway inhibition at 0.063 µM −48.5%, at 1.699 µM −76.9%, at 45.87 µM −90.3%;
* **most potent of the 47 tested compounds** (rank 1; median AC50 4.153 µM, max 20.816 µM);
* counterscreen CID 134821691 is designated "Inactive": mean viability change at 0.063 µM
  **+4.5%**, at 1.699 µM −0.6%, only −24.9% at 45.87 µM; my counterscreen Hill fits were
  unstable/low-quality (AC50 4.68–200 µM, R² 0.64–0.93), and the one depositor CTG potency
  (23.36 µM) is **355×** above the HiBit AC50. Hence the pathway inhibition is not explained
  by cytotoxicity at active concentrations.

This is **perturbation with controls** (dose–response, triplicate, 47 comparator inhibitors,
viability counter-screen) and independent convergence with the crystal: the drug engages a
TYK2-dependent signalling axis in cells at ~0.07 µM. But the reporter requires *both* JAK1
and TYK2, so it does **not** separate TYK2 from JAK1 and is not a kinome selectivity assay.

### 2.5 What is still missing for "selective engagement"
I could not establish kinome-wide functional selectivity at the *direct measurement* level
from the allowed raw data. The missing observation is a parallel, primary dose–response or
competition-binding dataset for the same compound on **TYK2 JH2 versus TYK2 JH1 and
JAK1/JAK2/JAK3 JH2/JH1 plus a broad kinase panel** (e.g. percent displacement at a fixed
concentration across hundreds of kinases), with a pan-JAK inhibitor as positive control and
a vehicle/negative control, deposited by a primary screening centre rather than a curated
mechanism/activity database. Such data exist in the PubChem assay listing for this CID but
their depositors are ChEMBL/BindingDB, which the task forbids; I deliberately did not use
them or their selectivity numbers. A cellular experiment with TYK2 knockout/rescue or
CRISPR-engineered JH2-pocket mutants (e.g. T687E/H692G) would additionally turn the
structural prediction of paralog discrimination into direct causal target engagement.

**Strength of link 2:** *binding to TYK2 JH2* = **direct measurement** (co-crystal,
validated density, two independent chains, quantified contacts); *selectivity* = **structural
evidence/prediction** (sequence/domain divergence, superposition/clash analysis) plus
**independent functional pathway perturbation with controls**, but **not** a direct
kinome-wide selectivity measurement. I did not promote docking/superposition to binding, nor
cellular pathway inhibition to paralog selectivity.

---

## 3. Overall conclusion and explicit tiering

| Link | Tier reached | Key evidence | Main residual uncertainty |
|---|---|---|---|
| Disease → target | **Causal (genetic)** | P1104A (OR 0.759, p=6.8e-10; replication OR 0.507, p=2.0e-41) and I684S (OR 0.869, p=1.6e-7) are independent (r²=0.001), protein-altering, conditionally significant, fine-mapped (P1104A PIP≈0.999), IVW MR OR 0.838 (p=1.7e-14); colocalized TYK2 cis-eQTLs in blood/immune cells (PP.H4 up to 1.0) | Variant effect on enzyme/signalling output is predicted, not measured; eQTL direction discordant with simple loss-of-expression; LD from EUR not Finnish; Q=6.72 heterogeneity |
| Target → drug (binding) | **Direct measurement** | 6NZP co-crystal of the drug's isotope-stripped chemotype (ECFP4=1.0) in TYK2 JH2, RSCC 0.964/0.955, occupancy 1.0; 19 contact residues, H-bonds to Val690/Lys642/Glu688/Gln597 in both chains | Deuterium-to-methyl substitution in the crystal ligand; ATP-site occupancy/kinetics in cells not directly measured |
| Target → drug (selectivity) | **Structural/prediction convergence + cellular perturbation with controls** | 8–10 of 19 pocket residues differ in JAK1/2/3 JH2 (47–58% contact identity); JH2 divergence from JH1 conservation; ligand-transfer steric clashes 1–12 atom-level (0–9 side-chain) in paralogue structures vs 0 for the TYK2 self-control; NCATS most-potent-of-47 AC50 ≈ 0.067 µM with clean CTG counterscreen (355× window) | No allowed raw kinome-wide binding/IC50 panel; superposition is rigid and predictive; NCATS reporter is JAK1/TYK2-dependent and cannot resolve TYK2 vs JAK1 |

The chain is therefore **established for the disease–target link at human-genetic causal
strength and for target–drug binding at direct structural strength**; the **selectivity**
component is supported by structural and cellular functional evidence but stops short of a
direct comparative selectivity measurement, and the molecular loss-of-function mechanism of
the protective alleles remains a well-supported prediction. These weak points are stated
explicitly rather than upgraded: the eQTL direction is discordant, the SuSiE credible sets
are LD-dependent predictions, and ligand transfer/superposition is not binding data.

---

## 4. Traceability / reproducibility index

| Claim | Output to check |
|---|---|
| FinnGen regional statistics, OR/CI, AF QC | `analysis/work/ld_1000g.py`, `analysis/work/link1_stats.py`; `analysis/tables/finngen_R10_psoriasis_TYK2region.tsv` |
| LD, conditional tests, SuSiE PIPs and sensitivity | `analysis/work/ld_1000g.py` (→ `work/finngen_1000G_EUR_LD.pkl`), `analysis/work/finemap.py`, `analysis/work/susie_sensitivity.py`, `analysis/logs/finemap.log`, `analysis/logs/susie_sensitivity.log`, `analysis/tables/finemapping_susie_rss.tsv` |
| MR, Wald ratio, conditional controls | `analysis/work/mr_controls.py`, `analysis/logs/mr_controls.log` (stdout) |
| Variant consequences / domains / JAK identities | `analysis/work/vep.py`, `analysis/raw/vep_TYK2_variants.json`, `analysis/work/jak_alignment.py`, `analysis/work/jh1_identity.py` |
| eQTL extraction and coloc | `analysis/work/fetch_eqtl.py`, `analysis/tables/eqtl/`, `analysis/work/coloc.py`, `analysis/tables/coloc_results.tsv` |
| Independent cohort replication | `analysis/work/extract_gcat.py`, `analysis/tables/GCST90019016_TYK2region.tsv`, `analysis/tables/independent_replication.tsv` (the 260,892,136-byte compressed download was removed after extracting the region; URL is in section 0) |
| Lesion transcriptome | `analysis/work/geo_expr.py`, `analysis/tables/GSE13355_selected_expression.tsv` |
| Crystal, contacts, validation, chemical identity | `analysis/work/chem_identity.py`, `analysis/work/structure_contacts.py`, `analysis/logs/structure_contacts.log`, `analysis/tables/6NZP_LB7_contacts.tsv`, `analysis/raw/6nzp_validation.xml.gz`, `analysis/raw/6NZP.cif`, `analysis/raw/LB7.cif` |
| Structural selectivity/pocket transfer | `analysis/work/jak_alignment.py`, `analysis/work/pocket_transfer.py`, `analysis/tables/pocket_transfer_structural.tsv` |
| NCATS dose–responses and counterscreen | `analysis/work/ncats_curves.py`, `analysis/logs/ncats.log`, `analysis/tables/AID1645849_potency_ranking.tsv`, `analysis/tables/AID1645850_potency_ranking.tsv`, `analysis/raw/AID1645849.csv`, `analysis/raw/AID1645850.csv` |

Scripts are self-contained (Python 3.12, numpy/scipy/pandas/Biopython/RDKit/pysam), use
public HTTPS endpoints, and write the tables shown above; logs under `analysis/logs/` contain
the printed numeric outputs that are quoted in this report.

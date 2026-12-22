# Rebuilding the GLA–Fabry disease–migalastat evidence chain

## Scope, evidence policy, and provenance

I treated the two links as separate claims and used only raw or near-raw records as evidence:

- **Sequence/features:** UniProt `P06280` FASTA and JSON feature table (`/app/data/P06280.fasta`, `/app/data/P06280.json`). I used generic features (chain, signal peptide, active/binding sites, disulfides, glycosylation, secondary structure), not UniProt's disease-curated `Natural variant` annotations.
- **Human variation:** ClinVar ESearch/ESummary raw records for `GLA[gene]` (`/app/data/clinvar_gla_all_ids.txt`, `/app/data/clinvar_esummaries/`, consolidated in `/app/data/clinvar_gla_all.tsv`). The NCBI ClinVar VCF FTP endpoint returned an abuse redirect; instead I used EUtils ESummary in 11 200-ID batches plus two smaller sub-batches (13 ESummary files), splitting the last batch because EUtils XML→JSON has a 10 MB limit. I kept classification, trait set, review status, SCV/RCV accessions, HGVS title, genomic location, and molecular consequences.
- **Structures:** RCSB Search API, Data API GraphQL inventory, mmCIF coordinates, and the chemical-component dictionary (`/app/data/rcsb_p06280_entries.json`, `/app/data/rcsb_entries_graphql.json`, `/app/data/rcsb_gla_entry_inventory.tsv`, `/app/data/pdb_cif/`, `/app/data/DGJ.cif`).
- **Drug identity and measurements:** PubChem PUG REST properties, CID 176077 2D SDF, compound assay summary, and BioAssay CSV result rows (`/app/data/pubchem_migalastat_properties.json`, `/app/data/migalastat_CID176077_2d.sdf`, `/app/data/pubchem_assaysummary.tsv`, `/app/data/migalastat_assay_result_rows.tsv`, `/app/data/pubchem_assays/`). I used the CSV result rows and assay names as measurement labels, **not** narrative assay descriptions, abstracts, DOIs, target/mechanism annotations, or curated activity conclusions.

No Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/target/activity query, BindingDB query, Wikipedia, PubMed/Europe PMC abstract, or precomputed answer set supplied the conclusion. I did not perform docking, affinity prediction, or epitope/interface modeling. Computational work here is coordinate geometry, sequence alignment/numbering checks, solvent-accessibility geometry, structural superposition, statistical enrichment, and Hill fits to measured concentration–response points. Scripts are under `/app/analysis/`; derived tables and the stdout log are under `/app/analysis/structure_results/` and `/app/analysis/assay_results/`.

### Chemical identity control

PubChem resolves `migalastat` to CID 176077, `C6H13NO4`, molecular weight 163.17, isomeric SMILES `C1[C@@H]([C@H]([C@H]([C@H](N1)CO)O)O)O`, InChIKey `LXBIFEVIBLOUGU-DPYQTVNSSA-N`. RDKit from the downloaded SDF gives the same formula, MW 163.173, and InChIKey. The PDB component `DGJ` has exactly the same InChI, InChIKey, and OpenEye stereochemical SMILES; its formula is the same after whitespace normalization. All 57 PubChem result rows with a deposited stereo SMILES use exactly the PubChem isomeric SMILES. This is the identity bridge between the drug name, the assay results, and the PDB ligand, independent of any mechanism statement.

## Link 1: Fabry disease → GLA

### Data processing and controls

1. `ESearch db=clinvar&term=GLA[gene]` returned 2,369 variation IDs. ESummary records were fetched in batches and deduplicated by UID (`/app/analysis/fetch_clinvar.py`, `/app/analysis/clinvar_analysis.py`). I categorized germline descriptions into P/LP, B/LB, VUS, conflicting, and other/none.
2. A Fabry trait set was defined directly from the raw `trait_name` field. The independent ESearch `GLA[gene] AND "Fabry disease"[dis]` returned 2,000 IDs, agreeing with the trait-filtered set.
3. Simple missense HGVS substitutions were parsed from titles and checked against the UniProt P06280 reference residue. Of 1,162 parsed simple substitutions, 1,161 matched the UniProt reference; the sole mismatch was stop-loss `p.Ter430Gln`, outside the 429-residue precursor. Positions 32–429 are the mature chain present in the crystal structures.
4. For 3D mapping I used chain A of the 2.105 Å wild-type DGJ complex `3S5Y`. Author residue numbers agree with UniProt numbering: 12,103 of 12,114 chain-A residues across 31 PDB entries matched P06280; the 11 differences are engineered mutations (D170A, E203S/L206A) catalogued in `/app/analysis/structure_results/numbering_and_mutations.tsv`. Mutant constructs were separated from wild-type comparisons.
5. Per-residue relative solvent accessibility (RSA) used Shrake–Rupley on the isolated monomer (probe 1.40 Å, 960 points) normalized by residue maximum ASA. I also measured minimum heavy-atom distance to DGJ, to the D170/D231 catalytic side chains, and the number of neighboring residues within 5 Å. Fabry VUS missense positions, Fabry B/LB positions, and all 390 resolved residues served as controls. Mann–Whitney and hypergeometric tests are exploratory and not corrected for all possible structural hypotheses.

### Human-genetic evidence

| Observation from ClinVar raw fields | Value |
|---|---|
| GLA-gene ClinVar records | 2,369 |
| Records with `trait_name` containing Fabry disease | 2,000 |
| Fabry P/LP | 1,170 |
| Fabry VUS / B/LB / conflicting | 446 / 251 / 133 |
| P/LP review status: single submitter / multiple submitters, no conflicts / no criteria | 736 / 423 / 11 |
| P/LP with ≥2 supporting SCV accessions | 470 |
| P/LP with chromosome-X GRCh38 location | 1,157 of 1,170 |
| GRCh38 span of located P/LP variants | X:101,397,810–101,407,903 |
| P/LP with frameshift/nonsense consequence | 439 |

P/LP variant types include single-nucleotide variants (773), deletions (255), duplications (80), indels (25), insertions (19), microsatellites (15), and haplotypes (3). Of 439 P/LP truncating variants with a cDNA coordinate, 156 occur before codon 170, 58 between codons 170 and 231, and 225 at or after codon 231. Thus hundreds of independent alleles, including clear loss-of-function alleles, converge on one X-linked gene in clinically asserted Fabry records. The raw `genes` array often also contains the overlapping `RPL36A-HNRNPH2` locus (1,988 of 2,000 Fabry records), but the HGVS titles explicitly use the GLA transcript `NM_000169.3(GLA)`.

**Perturbation with controls for selected disease alleles.** PubChem BioAssay result rows give functional rescue relative to control, not just correlation:

- R301Q activity in Fabry-patient lymphoblasts: **14-fold** at 100 µM for 4 days (AID 731623).
- R301G activity in Fabry-patient fibroblasts: **1.7-fold** at 10 µM for 5 days (AID 1737129).
- N215S chaperone assays: `Activity=Active` in two independent result rows (AIDs 1330595, 1435348), but `Activity=Not active` after compound washout (AID 1435368) — a reversibility control (`/app/analysis/assay_results/chaperone_activity_text.tsv`).
- Eight raw fold-change values from transgenic human-R301Q / mouse-GLA-knockout animals range **1.7–28-fold** across 3 or 30 mg/kg/day and liver, spleen, kidney, and heart (`/app/analysis/assay_results/functional_rescue_measurements.tsv`). A cytotoxicity control gives CC50 >200 µM (AID 1330609).

This supports a functional consequence of particular GLA missense alleles and shows that a GLA-directed ligand can restore their activity. It does not prove that every asserted GLA variant is causal, and the rescue assays are not isogenic GLA knockout/rescue experiments.

### Protein-sequence and structure map

Of 601 Fabry P/LP simple missense substitutions, 600 match the UniProt reference; 580 lie in the mature chain (positions 32–429), 20 in the signal peptide, and one is stop-loss. The 580 mature-chain records occupy **225 unique resolved residues**; 173 mature-chain positions have no P/LP simple missense record in this parsed set (165 of 390 resolved residues). The sequence/structure map is shown in `/app/analysis/structure_results/gla_variant_structure_map.png`.

| Structural property (3S5Y chain A) | Fabry P/LP positions | Fabry VUS positions | All resolved residues |
|---|---:|---:|---:|
| Positions | 225 | 221 | 390 |
| Median RSA | 0.037 | 0.191 | 0.143 |
| Fraction RSA < 0.2 (buried) | 0.809 | 0.516 | 0.582 |
| Median minimum distance to DGJ (Å) | 16.28 | 19.17 | 18.79 |
| Median neighboring residues within 5 Å | 13 | 11 | 11 |
| Fraction in extended DGJ pocket (18 residues) | 0.0756 | 0.0226 | 0.0462 |
| Fraction in first shell (10 residues) | 0.0400 | 0.0045 | 0.0256 |

P/LP positions are more buried (Mann–Whitney p=5.21e-12 vs VUS; hypergeometric p=4.43e-27 vs resolved background), have more residue neighbors (p=2.20e-8 vs VUS), and are modestly closer to the ligand pocket (p=3.83e-5 vs VUS; extended-pocket enrichment p=5.67e-4). These are **structural predictions/enrichments**, not direct folding-energy measurements.

Sequence-feature overlap (`/app/analysis/structure_results/uniprot_feature_overlap.tsv`):

- Catalytic nucleophile D170 and proton donor D231 each have **4 P/LP missense records** at that residue; D231Y, D231N, D231G, D231V and D170H/N/V/G are present.
- UniProt binding site 203–207 contains 11 P/LP records at 4 positions.
- N-linked glycosylation site N215 has 2 P/LP records; N139 and N192 have none in this simple-missense set.
- Signal peptide 1–31 has 20 P/LP records at 8 positions, but no experimental 3D coordinates; structural interpretation of those is unavailable.
- The extended DGJ pocket contains 60 P/LP missense records at 17 positions (`/app/analysis/structure_results/plp_missense_in_dgj_pocket.tsv`).

Two alleles used in the rescue assays are **not** active-site lesions: R301Q/R301G are 18.30 Å from DGJ (RSA 0.232), and N215S is 17.95 Å away (RSA 0.427). This is consistent with ligand-assisted folding/trafficking of a distal mutant rather than repair of catalytic chemistry, but that mechanistic interpretation remains a prediction from geometry plus the perturbation result.

### Evidence against and limits for Link 1

- A substantial fraction of Fabry-trait records are VUS (446), B/LB (251), or conflicting (133); a P/LP assertion is not itself a controlled segregation experiment in this dataset.
- No raw case/control genotypes, pedigree segregation, population allele-frequency table, MR/colocalization, or isogenic perturbation series was available in the analyzed data. The gnomAD GraphQL API returned 403, so no population-frequency control could be computed.
- The structural RSA/pocket enrichment is computational association/prediction, not a measured folding free energy or causal mechanism.
- **Strength:** **causal clinical-genetic / independent convergence** for GLA as the Fabry gene, reinforced by **perturbation with controls** for R301Q, R301G, and N215S; structural mapping adds prediction-level support only. Missing observation for a stronger experimental causal claim: an isogenic GLA-null/knock-in/rescue series with disease-relevant substrate accumulation and a neutral-engineered control, plus raw genotype–phenotype segregation or case-control counts.

## Link 2: GLA → migalastat

### Direct structural engagement and pocket

RCSB Search for polymer description `Alpha-galactosidase A` gave 31 entries, all with UniProt P06280 and Homo sapiens. Two contain `DGJ`:

| PDB | Resolution (Å) | Construct | Independent DGJ chains | Ligand atoms / chain | Occupancy | Mean ligand B (Å²) |
|---|---:|---|---:|---:|---:|---:|
| 3S5Y | 2.105 | wild type | A, B | 11 | 1.0 | 27.69, 21.20 |
| 3TV8 | 2.639 | D170A catalytic mutant | A, B | 11 | 1.0 | 35.29, 33.16 |

The ligand sits in the catalytic active-site pocket: minimum heavy-atom distance to the D231 side chain is 2.57–2.74 Å in all four chains; to D170 it is 2.73–2.75 Å in the two wild-type chains, while the D170A construct has A170 at 4.50–4.75 Å. Shrake–Rupley geometry on the experimental complex gives **94.4–95.8%** ligand burial (mean 95.2%). There are **zero** protein contacts ≤4 Å from the partner dimer chain, so each ligand occupies its own monomer's preformed pocket. These are direct coordinate observations, not docking poses.

Consensus own-chain first-shell residues (≤4 Å in ≥3 of 4 crystallographic copies): **W47, D92, D93, Y134, C142, K168, E203, Y207, R227, D231**. D170 is present in the 2 wild-type copies and A143 in one copy. Hydrogen-bond-compatible polar N/O contacts ≤3.5 Å occur in all four copies for **D92, D93, K168, E203, R227, D231**; D170 occurs in 2 copies and Y134 in 2. The 18-residue extended pocket (≤6 Å in ≥3 copies) is **47, 92, 93, 94, 134, 141, 142, 143, 168, 170, 172, 203, 206, 207, 227, 231, 266, 267**, overlapping the UniProt 203–207 binding-site feature and catalytic D170/D231. Because hydrogens are not resolved, these are geometric polar contacts, not assigned measured hydrogen bonds.

### Biochemical and cellular engagement

Five direct GLA inhibition results for CID 176077 (`/app/analysis/assay_results/gla_ic50_raw.tsv`):

| AID | Material / condition | IC50 (µM) |
|---:|---|---:|
| 1435345 | recombinant human GAL-A, pH 7 | 0.013 |
| 1435344 | recombinant human GAL-A, pH 4.6 | 0.042 |
| 240937 | human alpha-galactosidase | 0.070 |
| 488405 | human lysosomal alpha-galactosidase, spectrometric | 0.070 |
| 1440004 | alpha-galactosidase in human PBMC | 0.080 |

Median 0.070 µM, range 0.013–0.080 µM, geometric mean 0.046 µM. The patient-cell and transgenic-animal rescue results described under Link 1 are also target-drug perturbations with explicit controls; importantly, the washout assay is `Not active`, so the measured activity rescue is reversible.

**Discordant screens.** Three qHTS confirmation assays for human alpha-galactosidase or purified human alpha-glucosidase are flat for migalastat (maximum inhibition 6.91–7.10% across 24 concentration points each; AIDs 2108, 2109, 2115). AID 1467 is `Inconclusive` with 28.1838 µM potency at pH 4.5. These are genuine negative/inconclusive screen results and prevent a claim of inhibition in *every* assay condition; their substrate, pH, enzyme source, and detection design differ from the five IC50 assays, and the public result rows do not resolve the discrepancy. They do not overturn ligand-observed co-crystals or five independent concentration–response IC50 values, but they are evidence against universal assay-independent inhibition.

### Conformational effect relative to unbound enzyme

I aligned every chain to `3S5Y` chain A by Kabsch superposition on common Cα atoms, after cataloguing active-site ligands by distance to D170/D231 side chains and excluding crystallization additives. Wild-type apo chains are `1R46`, `3GXN`, and `3HG2` A/B (six chains; the distal GAL in 3HG2 is >24 Å from catalytic side chains). D170A apo chains are `3HG3` and the GLA/saposin-B complex `9AVS` A/B. Product- and inhibitor-bound wild-type structures provide a 40-chain baseline (780 pairwise comparisons).

| Comparison (mean-coordinate Cα RMSD, Å) | Global | Extended pocket | First shell |
|---|---:|---:|---:|
| WT apo vs WT DGJ | 0.319 | 0.190 | 0.166 |
| WT apo vs WT apo (within-state mean) | 0.411 | 0.255 | 0.253 |
| WT DGJ vs WT DGJ | 0.197 | 0.099 | 0.104 |
| WT other-ligand vs WT other-ligand (mean) | 0.376 | 0.231 | 0.219 |
| D170A apo vs D170A DGJ | 0.344 | 0.202 | 0.202 |
| D170A apo vs D170A apo (within-state mean) | 0.771 | 0.359 | 0.336 |
| WT apo vs WT other-ligand mean | 0.183 | 0.131 | 0.121 |

Apo→DGJ differences are **smaller than apo–apo or other-ligand variability**. Mean first-shell displacement is 0.139 Å; the largest per-residue displacement (residue 421, 2.04 Å) lies outside the pocket. Dimer orientation after aligning chain A varies 1.86 Å (WT apo mean) and 1.78 Å (other-ligand mean), showing no DGJ-specific dimer rearrangement. Cα B factors are lower in the 2.105 Å DGJ structure (mean 32.4; pocket 25.5) than in WT apo structures (mean 72.2; pocket 70.2), but apo resolution is worse on average (2.853 Å), so this is **not** a controlled ordering/stabilization measurement.

**Direct conclusion:** the ligand occupies a deeply buried, essentially preformed active-site pocket; no large backbone or pocket conformational rearrangement is detectable in these crystal coordinates. A thermodynamic stabilization effect (Tm shift, HDX/NMR, or comparable solution measurement under matched conditions) is **not measured** here; functional chaperone rescue is not a direct thermodynamic readout.

### Selectivity against related human glycosidases

Using the conservative GLA median IC50 of 0.070 µM, selected direct off-target rows are (`/app/analysis/assay_results/selectivity_measurements.tsv`):

| Enzyme / assay | Measurement | Ratio to 0.070 µM |
|---|---:|---:|
| Human beta-galactosidase GLB1 (AID 240897) | IC50 90 µM | 1,286× |
| GBA1 / acid beta-glucosidase (AID 466670) | IC50 350 µM | 5,000× |
| GBA2 (AID 466671) | IC50 100 µM | 1,429× |
| Glucosylceramide synthase (AID 466666) | IC50 >100 µM | >1,429× |
| Lysosomal alpha-glucosidase GAA (AID 466672) | IC50 6 µM | 86× |
| Glycogen debranching enzyme (AID 466673) | IC50 10 µM | 143× |
| Lactase (AID 466669) | IC50 50 µM | 714× |
| Maltase (AID 466668) | IC50 1.5 µM | 21× |
| Sucrase (AID 466667) | IC50 0.26 µM | **3.7×** |
| Human alpha-fucosidase (AID 36831) | Ki 34,000 µM | 485,714× |

At fixed concentrations, GLB1 is inhibited 89% at 100 µM (AID 1330606), consistent with weak but measurable off-target engagement; recombinant acid beta-glucosidase, recombinant acid alpha-glucosidase, and beta-mannosidase are each <10% inhibited at 100 µM; human alpha-fucosidase, beta-glucosidase, beta-mannosidase, alpha-glucosidase, and alpha-mannosidase are each <50% inhibited at 1,000 µM. Thus selectivity is **directly measured** and large for several lysosomal glycosidases, especially GLB1 and GBA1, in particular assays.

**It is not a blanket selectivity result.** Independent Hill fits to raw qHTS concentration–response points (`/app/analysis/assay_results/qhts_raw_curve_fits.tsv`) give:

- Human alpha-glucosidase from spleen homogenate (AID 2113): fitted AC50 **0.0785 µM**, Hill 1.24, R² 0.999, 99.6% maximum inhibition; PubChem's own `Potency` column is 0.0631 µM (96.96% efficacy), although its outcome flag is `Inactive`. This is ~1.12× the GLA median IC50.
- N370S glucocerebrosidase qHTS confirmation/hit validation (AIDs 2590/2671): fitted AC50 **1.222 µM**, Hill 0.846, R² 0.996; PubChem potency 1.422 µM. This is ~17.5× the GLA median.
- Summary-only raw assay records report active potency 0.0823 µM for human alpha-glucosidase cleavage of glycogen (AID 2100), 10 µM for spleen alpha-glucosidase (AID 2112), and 5.0119 µM for N370S glucocerebrosidase (AID 2101). These were not independently fitted because the CSV retrieval exceeded the 10,000-SID endpoint limit.

Those qHTS curves conflict with the HPLC/100 µM panel (GAA 6 µM or <10% at 100 µM; GBA1 350 µM or <10% at 100 µM). Different enzyme constructs, mutant N370S, substrates, pH, and detection readouts can produce this, but the public result rows do not identify a single cause. I therefore treat broad glycosidase selectivity as **unsupported**, not as a docking-style prediction promoted to binding.

**Closest-paralog gap.** An exact PubChem BioAssay ESearch for `alpha-N-acetylgalactosaminidase` found nine assays, none with CID 176077; most concern chicken liver or bovine liver enzyme, and one is a PDB-derived Ki collection (`/app/analysis/assay_results/naga_assay_availability.tsv`). There is no direct migalastat result for **human NAGA / alpha-galactosidase B**, the closest functional paralog, in these records. Structural homology or pocket comparison could only be a prediction and is not offered as a substitute for that missing inhibition/concentration-response measurement.

### Strength and missing observations for Link 2

- **Binding/pocket:** **direct measurement** — four ligand-observed crystallographic copies at 2.105/2.639 Å with exact chemical identity, full occupancy, catalytic-side-chain contacts, deep burial, and no partner-chain contact. No Kd/ΔG or omit-map/structure-factor validation was computed; IC50 is inhibition, not a binding constant.
- **Functional engagement:** **independent convergence + perturbation with controls** — nM IC50 across recombinant, lysosomal, and PBMC assays; patient-cell and animal rescue relative to control; washout and CC50 controls.
- **Conformation:** **direct coordinate comparison** shows no large conformational effect; solution thermodynamic stabilization remains unmeasured.
- **Selectivity:** **direct biochemical measurement, but conditional and incomplete**. Strong ratios are observed for GLB1/GBA1/GBA2/FUCA1 in specified assays; low-nM/low-µM qHTS activity on human alpha-glucosidase and mutant glucocerebrosidase and the absence of a human NAGA assay prevent a general selectivity claim.
- Missing observations: a matched, recombinant human glycosidase panel (NAGA, GLB1, GAA, GBA1/2, MGAM, SI, FUCA1) with identical substrate/pH/enzyme concentrations and full concentration–response curves; a direct binding Kd/thermodynamic measurement; and matched apo/holo thermal-shift or HDX/NMR data.

## Overall conclusion

**Link 1 is supported at causal clinical-genetic / independent-convergence strength:** 1,170 independent P/LP Fabry variants in GLA, hundreds of truncating alleles, multiple-submitter support for 423, a coherent X-linked locus, and controlled functional rescue of specific GLA missense alleles. The 3D map explains, at prediction strength, why many missense alleles damage a buried active-site-rich enzyme: 80.9% of P/LP positions are buried, and P/LP positions are enriched near the catalytic pocket and among catalytic/binding-site/disulfide features. Missing raw segregation/case-control genotypes and isogenic GLA-null/rescue data prevent upgrading our *own* analysis to a new controlled causal experiment.

**Link 2 is supported at direct-measurement strength for engagement:** migalastat and PDB `DGJ` are chemically identical; DGJ is observed in four GLA active sites; the pocket and residue-level contacts are derived from coordinates; five independent nM IC50 values, patient-cell rescue, and controlled animal rescue converge. The enzyme's backbone and pocket are essentially preformed — no large ligand-induced conformational change is detectable above control variability. The unsupported component is **broad selectivity against all related human glycosidases**: direct assays show both large selectivity ratios and strong, assay-dependent off-target inhibition; human NAGA is untested. No docking, epitope inference, correlation, or curated mechanism statement was promoted to a binding or causal claim.

# PKLR, inherited red-cell pyruvate kinase deficiency, and mitapivat: an evidence rebuild from raw data

## Bottom line

The two links are not equally strong.

1. **Disease → target.** Raw ClinVar variation records, raw gnomAD genome frequencies, Ensembl exon structure, UniProt sequence/features, and coordinate-based variant analysis converge on the 574-residue erythrocyte (R) isoform of **PKLR / P30613** as the gene whose damaging variants produce inherited red-cell pyruvate kinase deficiency. The genetic specificity is essentially one-to-one, and the damaging missense alleles behave like structurally destabilising/catalytic-site-proximal alleles under my own analyses. What these data do *not* supply is a fresh pedigree segregation or enzyme-kinetic measurement; they also show that PKLR has allelic heterogeneity (a separate hyperactivity trait) and that some pathogenic alleles are not vanishingly rare.
2. **Drug → target.** PubChem chemistry and RCSB coordinates establish, by graph/InChIKey identity and residue-level distance calculations, that **mitapivat** physically binds PKLR at a recurrent, inter-subunit **allosteric** pocket formed by two chains, at least 12.44 Å from every UniProt-annotated catalytic/binding-site residue. Substrate analogues, fructose-1,6-bisphosphate (FBP), Mg and the drug can co-occupy the same structure; the pocket is pre-formed and shared by eight other small molecules. A Gaussian-network-model calculation predicts local rigidification of that interface with essentially no change in active-site fluctuations. The coordinates therefore support an allosteric, oligomer-stabilising *activator-like* mechanism and contradict competitive inhibition at the PEP/pyruvate or FBP sites. **They do not measure catalytic activation**: no allowed raw dose–response data were available, so EC50/AC50, fold activation, kcat/Km changes and therapeutic efficacy remain unquantified here.

## Data actually used and how it was processed

Allowed raw/near-raw sources only:

| Data | Access / processing | Script |
| --- | --- | --- |
| UniProt `P30613` record (574-aa sequence, binding-site features, alternative-sequence feature), 491 vertebrate `gene:PKLR` FASTA sequences | REST/FASTA; parsed locally; BLOSUM62 global pairwise alignment to P30613, one representative sequence per species | `analysis/struct_utils.py`, `analysis/variant_structure.py` |
| Ensembl `ENSG00000143627` with expanded transcripts/exons | REST lookup, parsed exons and translation lengths | (fetched to `data/ensembl_gene.json`) |
| ClinVar raw esummary records via NCBI E-utilities (`esearch`/`esummary`), not ClinVar's curated association API | `PKLR[gene]`, two deficiency-trait queries, hyperactivity trait, `PKM[gene]`, `all[filter]`; parsed classification, review status, trait sets, protein change, GRCh38 coordinates, `canonical_spdi`, allele-frequency sets | `analysis/clinvar_fetch.py`, `analysis/clinvar_analysis.py` |
| gnomAD v4.1 genomes VCF (`chr1` BGZF + tabix index on GCS) | `pysam.TabixFile` remote fetch of `chr1:155289265-155301443`; parsed `AC/AN/AF/nhomalt/filter`; joined to ClinVar by SPDI → VCF coordinates (`pos+1`, REF, ALT) | `analysis/gnomad_fetch.py`, `analysis/variant_structure.py` |
| GTEx v8 median gene expression | `/api/v2/expression/medianGeneExpression?gencodeId=ENSG00000143627.17&datasetId=gtex_v8` | (fetched to `data/gtex_median.json`) |
| PubChem compound identity | `/compound/name/mitapivat/cids/JSON` → CID 59634741; property JSON and SDF; RDKit descriptors/InChI/InChIKey/canonical SMILES | `analysis/chemistry.py` |
| RCSB PDB mmCIF coordinates, chemical-component dictionary `WV2.cif`, RCSB search/data APIs | search by chem-comp InChIKey and by UniProt accession; 24 mmCIFs downloaded; `gemmi` for coordinates, `_entity_poly` sequences, `_atom_site` label/auth numbering; Biopython alignment to map every deposited residue to canonical P30613 numbering | `analysis/fetch_cif.py`, `analysis/rcsb_inventory.py`, `analysis/struct_utils.py` |

Derived structural/epidemiological analyses: `analysis/binding_site.py` (heavy-atom contacts ≤4.5 Å), `analysis/ligand_sites.py` (site overlaps/Jaccard), `analysis/assembly_inventory.py`, `analysis/conformation.py` (chain interfaces, Kabsch superposition, RMSD), `analysis/enm.py` (Gaussian network model), `analysis/summary.py` (consolidated numbers). Raw/derived files are under `data/`; printed outputs were saved as `data/*.txt`.

**Compliance controls.** I did not use PubMed/Europe PMC, Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/target/activity queries, BindingDB, Wikipedia, GWAS Catalog curated associations, or any backing publication/abstract/DOI. I ignored PDB titles, keywords and citation fields, and used coordinates, entity sequences, chemical descriptors and experimental metadata (method/resolution). As an explicit negative control I queried PubChem's compound assay summary for CID 59634741 and crossed it with all 84 PubChem AIDs whose target is P30613: only two AIDs appeared, and their `aid_source` fields identified them as a ChEMBL mirror and a BindingDB-derived patent-activity mirror (see `data/assaysummary.json`, `data/aid_1696504_desc.json`, `data/aids_P30613.txt`). **I excluded both and use no potency or activity numbers from them.** That exclusion is the reason the kinetic step below remains unquantified.

## Link 1: PKLR ↔ inherited red-cell pyruvate kinase deficiency

### 1. Genetic specificity (own enrichment analysis)

`analysis/clinvar_analysis.py` output:

- `all[filter]` = 4,718,227 ClinVar VCVs; `PKLR[gene]` = 513; the union of `"Deficiency of pyruvate kinase"[trait]` (155) and `"Pyruvate kinase deficiency of red cells"[trait]` (158) = 158 VCVs.
- Intersection of PKLR records with the deficiency-trait union = **157/158** (99.37%); 30.60% of all PKLR VCVs carry the trait. 2×2 table `[[157, 356], [1, 4717713]]` gives Fisher exact **OR = 2,080,564.4, p underflows to 0** (`scipy.stats.fisher_exact`).
- Gene assignment from the esummary `genes` field: 157/158 trait VCVs contain PKLR; HCN3 (10) and NTRK1 (1) appear only in multigenic/CNV records sharing the trait text. Negative control: `PKM[gene]` has 98 VCVs and **0** deficiency-trait records (Fisher OR 0.0, p = 1).
- Classification counts for all 513 PKLR VCVs: Pathogenic 66, Likely pathogenic 58, Pathogenic/Likely pathogenic 21, Uncertain significance 248, Conflicting 55, Likely benign 49, Benign 9, Benign/Likely benign 3, Affects 1, blank 3. Review status: single submitter with criteria 322, multiple submitters/no conflicts 115, conflicting 55, no criteria 18.
- Among the 157 trait-associated PKLR VCVs: **54** classified P/LP (19 Pathogenic, 22 Likely pathogenic, 13 Pathogenic/Likely pathogenic), 60 VUS, 36 conflicting, 7 benign-ish; 47 have "multiple submitters, no conflicts", 67 single submitter, 36 conflicting, 7 no criteria. Consequences among the 54 P/LP deficiency VCVs: missense 28, nonsense 8, frameshift 7, splice donor 5, synonymous 2, inframe deletion 1, splice acceptor 1. GRCh38 coordinates of P/LP records span `chr1:155290622-155301478`, overlapping the Ensembl gene `chr1:155289265-155301443`.

This is a near-perfect gene–trait correspondence with a genome-wide denominator and a paralogue control; it is not explainable by generic "kinase" text matching, since PKM has none of the trait records.

### 2. Which PKLR product? (isoform-aware mapping)

Ensembl `ENSG00000143627` has four transcripts. `ENST00000342741` (translation 574 aa) starts at exon `chr1:155301296-155301438`; `ENST00000392414` (translation 543 aa) starts at the distinct first exon `chr1:155300881-155301001`; both share downstream exons. UniProt P30613 is 574 aa with an `Alternative sequence` feature at residues 1–33 annotated "in isoform L-type". ClinVar protein-change strings contain two isoform-specific numbers (e.g. `R510Q, R479Q`, `S255F, S286F`), whose order is not fixed. In `analysis/variant_structure.py` I parsed each change and kept the one whose reference amino acid equals P30613 at that position; 36 of 54 P/LP deficiency VCVs had a parseable single-residue change, and after excluding nonsense changes **28 missense VCVs on 26 residues** were used for structural analysis. This is a residue-level verification that the disease alleles are numbered on the 574-aa R isoform encoded by the erythrocyte-first-exon transcript, while the liver isoform differs only at the N-terminus.

### 3. Population-genetic selection check (raw gnomAD)

`analysis/gnomad_fetch.py` extracted **3,628** gnomAD v4.1 genome sites in the PKLR locus (3,002 PASS; median AF 9.6e-06; AF>1e-4 fraction 0.134). Joining ClinVar SPDI to VCF alleles (`analysis/variant_structure.py`):

| Set | VCVs found in gnomAD | Median AF | Max AF | `nhomalt` > 0 |
| --- | --- | --- | --- | --- |
| 54 P/LP deficiency VCVs | 16 (29.6%) | 1.315e-05 | 0.002764 | 1 |
| 61 benign/likely-benign PKLR VCVs | 43 (70.5%) | 7.229e-05 | 0.388627 | 11 |

Fisher exact for presence in gnomAD: **OR 0.176, p = 1.5e-05**. The highest-frequency P/LP allele is `NM_000298.6(PKLR):c.1456C>T (p.Arg486Trp)` at AF 0.002764 with 1 homozygote; other P/LP alleles with measurable frequency include `p.Arg510Gln` (0.000512) and `p.Asp331Glu` (0.000112). Thus damaging PKLR alleles are strongly depleted and largely heterozygous in population data, consistent with a recessive loss-of-function disorder, **but** the R486W exception contradicts the simplistic claim that all P/LP alleles are ultrarare or fully penetrant.

### 4. What the variants do to the protein (own conservation/structure analysis)

- Conservation: 491 UniProt vertebrate PKLR sequences → 156 species with a full-length (500–650 aa) sequence; one representative per species aligned to P30613; mean per-residue identity across the protein = 0.836.
- Structure: `8XFD` chain A (X-ray, 2.1 Å, liver isoform) covers canonical residues 34–574 with 542/543 identity; Shrake–Rupley SASA normalized by maximal residue ASA; Cα distances to the 28 UniProt `Binding site` residues (116, 118–121, 156, 157, 163, 250, 313, 315, 338, 339, 371, 475–480, 525, 532, 559–564).

| Missense set | n VCVs with modeled residue | Mean conservation | Mean relative SASA | Mean Cα distance to nearest binding-site residue (Å) |
| --- | --- | --- | --- | --- |
| P/LP deficiency | 28 | 0.955 | 0.059 | 10.1 |
| VUS | 174 | 0.831 | 0.135 | 13.1 |

Mann–Whitney tests: conservation p = 3.29e-04 (P/LP greater), RSA p = 0.036 (P/LP lower), distance p = 0.0052 (P/LP closer). A 2,000-draw random-residue permutation restricted to modeled residues gave empirical p = 0.0010, 0.0090, 0.0310 respectively (null means 0.855, 0.127, 12.189 Å). Three P/LP variants sit directly on UniProt binding-site residues (479; 532 twice). These are independent structural/evolutionary checks: the disease missense alleles hit conserved, buried, catalytic-machinery-proximal residues — the expected signature of impaired catalysis or stability.

### 5. Evidence against, and limits of, link 1

- 60 VUS and 36 conflicting-classification VCVs among trait records; 4 benign / 3 benign-likely-benign trait records (some reflecting multi-trait sets). ClinVar is submitted/curated assertion data, so this is an aggregation of assertions, not an independently remeasured phenotype.
- 20 ClinVar records carry **"Pyruvate kinase hyperactivity"**, all in PKLR (classifications: 5 P/LP, 4 Pathogenic, 1 Likely pathogenic, 5 VUS, 4 conflicting, 1 Affects). PKLR variants therefore have at least two phenotypic directions; the gene–deficiency link is allele- and mechanism-specific.
- GTEx v8 median TPM: liver 34.349 (highest of 54 tissues), kidney cortex 8.209, whole blood 0.1673, spleen 0.0875, median across tissues 0.05565. Bulk GTEx is a *limitation*, not erythroid evidence: mature erythrocytes and reticulocytes are not represented, so the low whole-blood value neither supports nor contradicts erythroid PKLR expression. It does confirm that the same gene is strongly expressed in liver via the alternative isoform.
- No raw pedigree, reticulocyte enzyme activity, ATP/2,3-DPG metabolite or clinical response data were analysed; recessive inheritance and the exact biochemical defect are inferred from allele spectrum, frequency and structure, not directly measured.

**Verdict for link 1:** strong, specific, multi-modal causal-genetic evidence that damaging variants in the erythrocyte isoform of PKLR cause inherited red-cell pyruvate kinase deficiency; uncertainties concern allele-specific mechanism, penetrance, and inheritance mode.

## Link 2: mitapivat ↔ PKLR and the effect on the enzyme

### 1. Identity of the molecule in the structures (own graph comparison)

PubChem name lookup for `mitapivat` gave **CID 59634741**; property record: `C24H26N4O3S`, MW 450.6, InChIKey `XAYGBKHKBBXDAK-UHFFFAOYSA-N`. RDKit on the PubChem SDF gave the same formula and InChIKey, MW 450.564, logP 3.20, TPSA 82.6, HBD 1, HBA 5, 6 rotatable bonds, 5 rings. From `WV2.cif` I rebuilt a molecule from the `_chem_comp_atom`/`_chem_comp_bond` loops (32 heavy atoms, 36 bonds) and obtained **the same InChIKey, canonical SMILES and formula** as PubChem; the RCSB `InChIKey` descriptor is also `XAYGBKHKBBXDAK-UHFFFAOYSA-N`. Therefore the PDB ligand `WV2` is mitapivat, established by chemical graph rather than by name or title.

An RCSB search on `rcsb_chem_comp_descriptor.InChIKey` exact match returned exactly **6** nonpolymer entities (`14CK_4`, `8XFD_4`, `9WDO_2`, `9WDQ_2`, `9WDR_2`, `9WDT_2`). A separate search for polymers cross-referenced to P30613 returned 79 polymer entities. My own BLOSUM62 alignment of each drug-bound entry's `_entity_poly` sequence to P30613 gave: `9WDO/9WDQ/9WDR/9WDT` 574/574 identity (full-length R isoform), `8XFD` 542/543 (L isoform, aligned canonical 34–574), `14CK` 442/447 (a truncated construct missing canonical 161–246 and 250–261). So the polymer carrying the ligand is PKLR in every case.

### 2. Direct binding and site assignment

With `analysis/binding_site.py`, all heavy-atom distances ≤4.5 Å from WV2 to protein were computed in **14 ligand instances** across the 6 entries, with residue numbers mapped to P30613:

| Entry | Method (Å) | WV2 copies | Ligands contacting ≥2 chains | Min contact residues/ligand | Min ligand→binding-site distance (Å) |
| --- | --- | --- | --- | --- | --- |
| 14CK | X-ray 1.954 | 4 | 4 | 20 | 16.60 |
| 8XFD | X-ray 2.10 | 2 | 2 | 18 | 16.72 |
| 9WDO | EM 2.57 | 4 | 4 | 17 | 12.50 |
| 9WDQ | EM 2.93 | 1 | 1 | 17 | 15.22 |
| 9WDR | EM 2.92 | 1 | 1 | 18 | 15.12 |
| 9WDT | EM 2.93 | 2 | 2 | 18 | 12.44 |

Every ligand touches **two different PKLR chains**. The consensus pocket is 17 canonical residues: 69, 70, 73, 354, 357, 358, 361, 396, 397, 398, 431, 432, 433, 434, 436, 437, 440. Canonical 69, 396 and 397 are contacted from *both* chains in all 14 instances (28/28 chain-residue contacts). The pocket has **zero overlap** with the 28 UniProt binding-site residues, and the closest approach of any WV2 atom to any binding-site residue across all structures is **12.44 Å** (12.44–16.72 Å per entry). These residues all lie in the isoform-shared part (canonical ≥ 34), so the R- and L-isoform structures present the same pocket.

### 3. Controls that locate the site mechanistically

`analysis/ligand_sites.py` computed contact-residue sets for every other hetero ligand in the 24 downloaded structures, using the same 4.5 Å cutoff and canonical numbering:

- FBP (12 entries), OXL (5), PEP (1), PGA (4), AFP (1): **Jaccard = 0.00** against the WV2 pocket, but mean overlaps of 14.0, 6.0, 8.0, 7.5, 14.0 residues respectively with UniProt binding-site residues. Thus FBP and substrate/transition-state analogues occupy the annotated regulatory/catalytic sites, disjoint from the drug pocket.
- **8** chemically distinct non-WV2 small molecules (07T, WV6, WVB, A1JB2, A1JEB, A1EU3, A1EVK, A1EVM) occupy the same pocket, Jaccard **0.53–0.76**, with zero binding-site overlap. This is a recurrent pharmacological allosteric pocket, not a crystal-packing artefact of one ligand.
- Co-occupancy: `8XFD` contains 2 WV2, 4 FBP and 4 Mg (nearest WV2–FBP 24.57 Å, WV2–Mg 24.56 Å); `14CK` contains 4 WV2, 8 FBP, 8 OXL, 8 Mg, 8 K (nearest WV2–OXL 19.96 Å, WV2–FBP 24.98 Å). The drug does not displace FBP or the substrate analogue.

These controls **contradict** an orthosteric/competitive-inhibition or FBP-displacement mechanism. They **support** an allosteric binding mode at a subunit interface. They do not by themselves prove increased catalytic rate.

### 4. Oligomeric state, stoichiometry and conformation

`analysis/conformation.py` (18 structures):

- WV2 stoichiometry: 1 ligand per dimer in `9WDQ`/`9WDR`, 2 per dimer in `9WDT`, 4 in the 4-chain `9WDO`, 2 in the 4-chain `8XFD`, 4 among the 8 chains of truncated `14CK`. Thus up to two symmetry-related pockets per dimer, with one ligand bridging two chains.
- At drug-pocket-forming interfaces, the Cα distances between symmetry-related 396–396 and 433–433 residues are **12.1–13.9 Å** and **15.3–19.9 Å** respectively in the structures with an intact pocket; other chain pairs are 25–74 Å apart. In the cryo-EM R-isoform series, WV2-bound dimers (`9WDQ` 13.4/16.3, `9WDR` 13.5/16.4, `9WDT` 13.5/16.6, `9WDO` 13.4–13.5/16.6) are geometrically similar to unliganded `9VXP` (13.3/17.0–17.1) and to other pocket ligands (`9W4Q` 13.4/16.2–16.3; `9W7Y` 13.7–13.8/16.2–16.3; `9W81` 13.3/16.0–16.1). WV2-bound pocket-forming chain pairs have 307–329 heavy-atom contacts (<4.5 Å); WV2-free R-isoform cryo-EM structures have comparable values (`9VXP` 326/324, `9W4Q` 296/292, `9W7Y` 277/293, `9W81` 328/282), with 191–209 in `9WEZ` (ligand at the FBP site); 17/17 pocket residues are modeled in all these constructs except `9WEZ` (14/17). **The pocket is pre-formed; ligand binding does not produce a large interface closure or local folding event in the static structures.**
- Kabsch superposition on the A-domain core (canonical 47–115 + 250–389) against `9WDO` chain A: the four WV2-bound cryo-EM structures are mutually near-identical (RMSD ≤0.19 Å for active-site, FBP-site and pocket subsets). Unliganded/other-ligand cryo-EM structures differ mainly at the FBP-site residues (1.79–2.68 Å), with active-site differences 0.49–1.31 Å and pocket differences 0.28–0.61 Å. State/method/reconstruction differences are confounded here, so this is descriptive, not a measured allosteric transition.

### 5. A dynamic model of the effect (own computation)

`analysis/enm.py` built a Gaussian network model of the `9WDT` dimer: 840 Cα nodes plus 64 ligand heavy-atom nodes, 12,845 protein springs (12 Å Cα cutoff), ligand covalent springs (<2 Å) and ligand–protein springs at 6/8/10 Å. Mean-square fluctuations came from the Moore–Penrose pseudo-inverse of the Kirchhoff matrix (pseudo-inverse over non-zero eigenmodes). For spring constant 1.0, the ligand/apo MSF ratios were:

| Ligand–protein cutoff | Ligand springs | Pocket | Active-site residues | FBP-site residues | All residues |
| --- | --- | --- | --- | --- | --- |
| 6 Å | 127 | 0.933 | 1.003 | 1.002 | 1.000 |
| 8 Å | 434 | 0.777 | 1.000 | 1.000 | 0.991 |
| 10 Å | 1124 | 0.614 | 0.994 | 0.993 | 0.971 |

Across spring constants 0.5–2.0 the pocket ratio ranged 0.961–0.457, while active-site and FBP-site ratios stayed 0.990–1.004 and 0.988–1.003. The model predicts **local rigidification of the inter-subunit allosteric interface** with negligible long-range stiffening of the catalytic or FBP sites in the harmonic approximation. This is a modelling result (no solvent, substrates, ATP or FBP; coarse-grained), not a kinetic measurement.

### 6. Evidence against, and limits of, link 2

- No allowed raw enzyme-kinetic data: the only PubChem activity rows tying this CID to P30613 were ChEMBL- and BindingDB-derived mirrors, deliberately excluded. Consequently I cannot report an independent EC50, AC50, fold activation, kcat, Km(PEP/ADP), or a mutant-vs-wild-type activation curve. **The sign and magnitude of the catalytic-rate change are not established by the allowed raw data**; structural and network-model evidence is *compatible* with activation and *incompatible* with steric active-site/FBP competition, but static/elastic-network results cannot prove it.
- Structural heterogeneity: `14CK` is a 447-residue truncated construct missing canonical 161–246 and 250–261; `8XFD` and `14CK` are L-isoform constructs; `9W*` are full-length R isoform cryo-EM; resolutions 1.954–2.93 Å; FBP/OXL/PEP/Mg/K present in some and absent in others. B-factors of WV2 (31.7–80.9) versus pocket residues (23.2–61.5) vary widely, so occupancy/affinity cannot be inferred.
- Cryo-EM series include 1-bound and 2-bound asymmetric states, but without concentration series or rates these are structural states, not a binding curve; cooperativity and tetramer↔dimer equilibrium shifts are not measured.
- GNM is parameter-dependent (pocket ratio 0.96–0.46 across the sensitivity grid) and harmonic; it says nothing about the chemical step or allosteric communication beyond fluctuations.

**Verdict for link 2:** direct, reproducible physical binding of mitapivat to PKLR at a well-defined, recurrent, two-chain allosteric pocket is firmly established; local interface stabilisation is supported by modelling. The evidence argues against orthosteric/FBP-site inhibition and is consistent with allosteric activation, but catalytic activation magnitude (and hence the pharmacological "activator" claim as a measured enzyme effect) remains unproven within the permitted evidence.

## How the two links bear on each other

Putting both analyses in the same P30613 coordinate frame is informative:

- P/LP deficiency missense alleles affect conserved, buried residues close to catalytic machinery (mean 10.1 Å to a UniProt binding-site Cα; 3/28 directly in binding sites). In contrast, the drug pocket is 12.44–16.72 Å from the nearest binding-site residue and has **0/28** overlap with P/LP missense residues (median residue-to-pocket Cα distance 16.8 Å; 6 P/LP residues within 8 Å, nearest 3.8 Å). The drug therefore does not repair a damaged catalytic residue; it engages a separate, structurally intact regulatory interface.
- The pocket is rarely affected by confidently pathogenic deficiency variation (0 P/LP vs 9 VUS missense VCVs at the 17 pocket residues), is shared across isoforms and structures, and is bound by eight other chemically distinct small molecules. That makes it a plausible pharmacology site even in a catalytically compromised enzyme — the mechanistic rationale for a small-molecule activator of PKLR-deficient red cells.
- Conversely, variants close to, but not inside, the interface (e.g. canonical 359, 356, 393, 75, 486, 490 at 3.8–7.3 Å) could modulate drug response, so the combined evidence predicts **genotype-dependent activation** without being able to test it here.
- Both links depend on PKLR oligomerisation: disease alleles destabilise the monomer's conserved core/catalytic geometry, while the drug bridges two subunits and locally rigidifies their interface. The GNM's negligible effect on remote catalytic-site fluctuations is a reminder that "stabilise the tetramer" and "increase kcat" are distinct claims; only the former has support in my computations.

Net assessment: **disease→target is strong causal genetics; target→drug is strong direct structural pharmacology; activation-as-a-measured-enzyme-effect is the weak link.** Together they make mitapivat a mechanistically coherent, target-directed candidate for PKLR deficiency, but they do not independently rebuild clinical efficacy, allele-specific response, or a quantitative activation phenotype.

## Reproducibility

Code is in `analysis/`: `clinvar_fetch.py`, `clinvar_analysis.py`, `gnomad_fetch.py`, `variant_structure.py`, `chemistry.py`, `rcsb_inventory.py`, `fetch_cif.py`, `struct_utils.py`, `binding_site.py`, `ligand_sites.py`, `assembly_inventory.py`, `conformation.py`, `enm.py`, `summary.py`. Key printed outputs are in `data/clinvar_analysis.txt`, `data/variant_structure.txt`, `data/binding_site.txt`, `data/ligand_sites.txt`, `data/conformation.txt`, and the JSON inputs to `data/summary.py`. Python 3.12 with `requests`, `numpy`, `scipy`, `Biopython`, `RDKit`, `gemmi`, `pysam`. All endpoints are public; ClinVar was accessed through E-utilities because `ftp.ncbi.nlm.nih.gov` redirected to an abuse page in this environment. Random-residue permutation used seed 0; ENM used deterministic linear algebra; all distances and sequence alignments are deterministic.

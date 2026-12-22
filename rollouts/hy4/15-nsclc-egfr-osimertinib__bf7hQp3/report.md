# Rebuilding the EGFR → EGFR-mutant lung adenocarcinoma → osimertinib evidence chain

## Verdict and strength labels

- **Disease–target:** **controlled perturbation with independent convergence**, but the mutation-to-dependency step itself remains **association, not causal**. EGFR knockout scores are exceptionally and specifically negative in canonical activating-mutant lung adenocarcinoma (LUAD), and the same genotype predicts osimertinib response; no isogenic allele-level experiment was available in the allowed raw data.
- **Target–drug, direct engagement:** **direct measurement**. Ten X-ray coordinate sets contain the exact PubChem-identical ligand in the EGFR kinase domain; seven explicitly annotate a Cys797 covalent connection, with sulfur–carbon distances in the covalent-bond range (1.801 Å in the clean L858R `6JWL` example). A wild-type EGFR complex is also present, so this is direct binding, not mutant-exclusive recognition.
- **Target–drug, mutant/WT selectivity:** **pharmacological perturbation with controls plus independent convergence at the cellular level**, not direct biochemical selectivity. Osimertinib is the most mutant-sensitizing compound in two independent GDSC2 response representations, and the effect survives a general-chemosensitivity control. A matched purified-kinase or live-cell target-occupancy dose–response for WT, exon19del, and L858R is missing; cellular selectivity could reflect differential dependence on EGFR rather than differential affinity.

No docking or molecular-dynamics score is used, and no correlation is promoted to causation.

## Data and provenance

| Raw/near-raw source | Local file or endpoint | Use |
| --- | --- | --- |
| DepMap Public 26Q1 Chronos gene effects and Public 25Q3 subset, mirrored as raw CSV | `/app/data/CRISPRGeneEffect_26Q1.csv`, `/app/data/CRISPR_25Q3_subsetted.csv` | genome-wide loss-of-function perturbation scores |
| DepMap model annotations and GDSC2 drug identities/AUC matrix | `/app/data/Model.csv`, `/app/data/PortalCompounds.csv`, `/app/data/GDSC2_AUC_Matrix.csv` | LUAD subtype, model-ID mapping, compound identity, drug sensitivity |
| cBioPortal `ccle_broad_2019` mutation/CNA/RNA molecular profiles and sequenced-sample list | `/app/data/ccle_EGFR_mutations.csv`, `/app/data/ccle_EGFR_cna.csv`, `/app/data/ccle_EGFR_rna.csv`, `/app/data/cbio_ccle_broad_2019_sequenced.json` | exact EGFR variant calls and expression/copy-number controls |
| Ensembl `ENST00000275493` exon lookup and GRCh37→GRCh38 mapping; UniProt `P00533` FASTA | `/app/analysis/scripts/validate_exon_coords.py`, `/app/analysis/scripts/verify_pdb_sequence.py` | exon assignment and PDB polymer-sequence verification |
| PubChem CID 71496458 PUG-REST record and SDF | `/app/data/osimertinib_CID71496458.sdf` | chemical identity only |
| RCSB Search/Data APIs, ligand `YY3` dictionary, and 10 mmCIF coordinate files | `/app/data/rcsb_osimertinib_inchikey_entries.json`, `/app/data/osimertinib_pdb_components.json`, `/app/data/YY3.cif`, `/app/data/*.cif` | exact-ligand structures and atom coordinates |
| GDSC2 raw-well re-scoring (release 8.5; 240,324 curves rebuilt from 15,069,449 wells) | `/app/data/GDSC2_rescored_public.csv.gz` | model-free `emax_obs`, viability, dose range, general-sensitivity control |

Compound identity was established from `CompoundID`, `CompoundName`, `InChIKey`, `PubChemCID`, and `SMILES` only; the `GeneSymbolOfTargets`/`TargetOrMechanism` columns of `PortalCompounds.csv`, `PUTATIVE_TARGET` in the re-scored table, PDB titles/abstracts, and curated association conclusions were not used as evidence. A provenance audit of 345 EGFR-target PubChem BioAssay descriptions found 334 ChEMBL-sourced and 11 BindingDB-sourced AIDs; all such activity values were excluded. No forbidden mechanism/activity database, PubMed/Europe PMC abstract, Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, Wikipedia, or chat-assistant conclusion enters the analysis. Public mirrors were used only for raw tables, not for a precomputed answer set.

Analysis scripts are under `/app/analysis/scripts/`; logs, tables, and JSON summaries are under `/app/analysis/results/`.

## Methods and controls

1. **Variant definition from coordinates, not a lookup.** Canonical activating lesions were called directly from cBioPortal protein changes: `L858R`, or `In_Frame_Del` with protein positions 744–747 to 748–753. Ensembl exon 19 of `ENST00000275493` is GRCh38 chr7:55,174,722–55,174,820; the representative deletion start GRCh37:55,242,465 maps to GRCh38:55,174,772 (exon rank 19). T790M maps to exon 20 and L858R to exon 21. Thus “exon 19 deletion” is a coordinate-derived label. EGFR-WT means a sequenced line with zero EGFR calls; lines with noncanonical EGFR calls were excluded from the primary contrast.
2. **Perturbation design.** Chronos scores are CRISPR loss-of-function effects; more negative means stronger dependency. The primary cohort was strict LUAD, sequenced, with a 26Q1 score: 48 lines comprising 4 activating (`ACT`), 37 WT, and 7 noncanonical-EGFR lines excluded. Tests used Mann–Whitney U, Welch t, 50,000–100,000 label permutations, 10,000 bootstraps, Cliff’s delta, and OLS with EGFR CNA, `log1p(RNA)`, and a data-derived common-essential control. A genome-wide rank over all 18,531 genes and a 25Q3 release check provided library-wide and technical controls.
3. **Chemical/structural identity.** RDKit converted the PubChem SDF to canonical SMILES/InChIKey and matched the DepMap compound record exactly. RCSB’s exact-InChIKey search selected 10 entries; their ligand `YY3` formula and InChIKey were checked against PubChem, each polymer sequence was aligned to UniProt P00533 using SIFTS coordinates, and ligand–protein distances and `_struct_conn` covalent annotations were computed from mmCIF `_atom_site` coordinates.
4. **Drug response and confounding controls.** Osimertinib was located by `DPC-000819`/GDSC2 drug 1919 using the exact InChIKey and PubChem CID. Two response representations were analyzed: DepMap’s GDSC2 AUC matrix and the independent raw-well re-scoring’s model-free `emax_obs`. All-compound ranks provided an unsupervised pharmacopeia control; median per-line response across all drugs controlled general chemosensitivity; identical dose ranges, cross-representation correlation, and cross-assay correlation with CRISPR scores tested consistency.

## Link 1: Do exon19del/L858R create an EGFR dependency that WT EGFR does not?

### Evidence for

The four strict-LUAD ACT lines with 26Q1 scores were HCC-827 (`E746_A750del`, −0.0038), HCC-827-GR5 (`E746_A750del`, −0.3110), NCI-H1975 (`L858R` plus a concurrent `T790M` call, −2.7841), and PC-14 (`E746_A750del`, −1.6675). The 37 WT lines had median −0.1329. The ACT and WT means were −1.1916 and −0.2416, a difference of −0.9500; the mean-difference permutation p was 0.00794. The 25Q3 release replicated the difference (−0.9143, permutation p = 0.0111), and 26Q1/25Q3 scores correlated at r = 0.9873 over 1,186 shared lines. These releases are technical reprocessings of overlapping screens, not independent experiments.

The effect is target-specific: EGFR ranked **3rd of 18,531 genes** for ACT-minus-WT mean Chronos (empirical upper-tail fraction 0.000162; mean-difference permutation p = 0.00308). ERBB2, ERBB3, MET, and ALK deltas were −0.0185, −0.0381, −0.1139, and −0.0404, respectively; KRAS was +0.7886. The common-essential control (1,173 genes whose 90th-percentile effect was below −0.4) differed by only −0.0203 (permutation p = 0.171), arguing against globally stronger CRISPR depletion in ACT lines.

ACT lines also had more EGFR amplification (mean CNA 2.0 vs 0.235; p = 0.000264) and higher RNA (median 112.49 vs 24.06; p = 0.00646), so genotype and dose/expression are correlated. Nevertheless, OLS including CNA, `log1p(RNA)`, and the common-essential control retained an ACT coefficient of −1.2553 (p = 0.005). Broader WT control sets gave ACT-minus-WT differences of −0.7207 in NSCLC (7 vs 75 lines, permutation p = 0.00280) and −0.7216 across all lineages (7 vs 823, p = 0.000260); these use the same seven ACT lines and therefore test control-group choice, not independent replication.

Independent convergence comes from pharmacology: across 39 LUAD lines with both measurements, EGFR Chronos score and osimertinib AUC correlated r = 0.6700 (p = 3.08e-6); more EGFR dependency tracks greater osimertinib sensitivity. The drug-response analyses below include additional mutant lines absent from the CRISPR cohort.

### Evidence against and limitations

The dependency is not uniform or absolute. Two of four ACT lines had scores above −0.5, including HCC-827 at −0.0038, while 6 of 37 WT lines were at or below −0.5 and one was at or below −1 (WT minimum −1.5739). The rank-based Mann–Whitney p in strict LUAD was 0.0729, Welch p was 0.2357, and the 95% bootstrap interval for the mean difference was [−2.0355, +0.0984], so the small ACT group and outlier-driven mean limit the strength of the simple group test. The strongest ACT line also carries T790M. CNA and RNA imbalance is a genuine confounder that OLS can only partly address with four ACT lines.

CRISPR perturbation directly tests loss of EGFR, but mutation status is observational across non-isogenic cell lines. Many co-occurring alterations and lineage states differ, so the data cannot establish that the activating allele *causes* the dependency. This link is therefore **controlled perturbation + independent convergence**, with the mutation→dependency component remaining **association**.

**Missing causal observation:** an isogenic LUAD pair in which only EGFR exon19del or L858R is base-edited to WT (or knocked into WT), followed by EGFR CRISPR/degron depletion and rescue with WT versus mutant allele, with guide counts and viability measured on the same background. That would upgrade the allele→dependency step to causal.

## Link 2a: Does osimertinib directly engage EGFR?

### Evidence for: direct measurement

PubChem CID 71496458 has formula C28H33N7O2 and InChIKey `DUYJMQONPNNFPI-UHFFFAOYSA-N`; RDKit recovered 37 heavy atoms, formula C28H33N7O2, and a canonical SMILES exactly equal to the DepMap compound SMILES. RCSB chemical component `YY3` has the same formula and InChIKey. An exact-InChIKey search returned 10 X-ray entries: `4ZAU`, `6JWL`, `6JX0`, `6JX4`, `6JXT`, `6LUD`, `7JXM`, `7JXP`, `7JXW`, `7K1H`.

Each polymer entity was verified against UniProt P00533. `4ZAU` was 327/327 identical to the aligned kinase segment (WT); `6JWL` was 326/327 with exactly L858R; `6LUD` had six substitutions including T790M, C797S, and L858R; the remainder had T790M, L858R, V948R, or expression-tag mutations. Thus the protein in the coordinates is EGFR, established from sequence rather than entry titles.

- WT `4ZAU` (2.80 Å): 54 ligand–protein heavy-atom pairs within 4 Å across 10 residues, including N4–Met793 N at 3.038 Å and N3–Met793 O at 3.108 Å. Its C9–Cys797 SG distance was 3.350 Å and no covalent connection was annotated: a well-defined noncovalent ATP-site pose.
- L858R `6JWL` (2.551 Å): 73 contacts across 12 residues, with N3–Met793 O at 2.889 Å and N4–Met793 N at 3.093 Å. Its `_struct_conn` record explicitly names `covale` between Cys797 SG and ligand atom C9; the measured distance was **1.801 Å**, a covalent C–S bond length.
- Seven of the ten structures annotate a covalent connection involving `YY3`; measured C9–side-chain distances are about 1.76–1.81 Å in the clean single-ligand examples. WT and L858R contact-residue sets share all 10 WT residues (Jaccard 0.833; the two extra L858R residues are Asp800 and Leu844), showing the same binding site.

This is **direct structural measurement**, repeated across independent crystallizations, with exact chemical identity and sequence controls. It supports physical engagement and Cys797-dependent covalent chemistry, not an affinity or selectivity coefficient.

### Evidence against / qualification

`4ZAU` demonstrates that the exact ligand occupies WT EGFR’s ATP site, so engagement is not exclusive to mutant EGFR. `6LUD` replaces Cys797 with serine (the mmCIF residue has OG, not SG), has no ligand covalent annotation, and its nearest ligand atom is 4.164 Å from the side-chain heteroatom. Static 2.05–2.80 Å coordinate models do not measure binding free energies, occupancy under physiological ATP, or kinetics; the noncovalent WT structure and C797S structure are especially important limits on any claim of absolute mutant-specific binding.

## Link 2b: Is selectivity between activating mutants and WT EGFR supported?

### Cellular pharmacological evidence

Using the identity-matched compound `DPC-000819`, GDSC2 AUC gave 4 ACT versus 49 WT strict-LUAD lines. ACT mean AUC was 0.5228 and WT 0.9123 (difference −0.3895; 95% bootstrap CI [−0.4244, −0.3516]; Mann–Whitney p = 3.42e-6; permutation p = 2.00e-5; Cliff’s delta = −1.0). All four ACT AUCs lay between 0.4892 and 0.5697; no WT AUC lay in that interval, although one WT line was 0.5718. The ACT drug-response lines were HCC-827, NCI-H1975, PC-14, and NCI-H3255; NCI-H3255 lacked a 26Q1 CRISPR score, while HCC-827-GR5 lacked an AUC, so the CRISPR and drug-response cohorts partially differ.

Osimertinib ranked **1st of 230 compounds** by ACT-minus-WT AUC (empirical fraction 0.00435). The next most mutant-sensitizing compounds were afatinib, AZD8931, erlotinib, and gefitinib. This is an unsupervised pharmacopeia-wide negative control; no target annotation was used. Compound responses are not fully independent, so the rank is descriptive rather than a multiple-testing-corrected p-value.

The independent GDSC2 raw-well re-scoring used the same 0.001001–1.0 µM dose range. For 3 ACT versus 31 WT strict-LUAD lines, model-free `emax_obs` was 0.6391 versus 0.2446 (difference +0.3945; Mann–Whitney p = 0.00886; permutation p = 0.00354; Cliff’s delta = 0.806). Viability at the maximum dose was 0.3935 versus 0.7748. Median `emax_obs` across all drugs per line, a general-chemosensitivity control, was 0.2511 versus 0.2519 (p = 0.477); OLS adjusting for it retained an ACT coefficient of +0.3953 (p = 0.001). Osimertinib also ranked 1st of 266 drugs by ACT-minus-WT `emax_obs`. The two response representations agree: AUC versus `emax_obs` correlated r = −0.8433 (p = 7.31e-10) in 33 matched lines.

Together with the CRISPR genome-wide rank and r = 0.670 cross-assay correlation, these are **independent convergence** and **pharmacological perturbation with concentration-series and library-wide/common-sensitivity controls**. The functional selectivity is strong, reproducible, and specific.

### What this does and does not establish

It does **not** establish direct biochemical selectivity for mutant EGFR protein. A WT EGFR co-crystal binds the same ligand at the same ATP site; cellular response can be mutant-selective because mutant tumors are addicted to EGFR signaling even if the drug also binds WT EGFR. The allowed raw datasets analyzed here contain no matched concentration–response measuring EGFR WT, exon19del, and L858R (±T790M) occupancy or catalytic inhibition under identical conditions. I therefore do not claim a mutant/WT affinity, Ki, or IC50 ratio, and I do not treat docking-like structural similarity as binding selectivity.

**Missing direct observation:** purified recombinant WT, exon19del, L858R, and L858R/T790M EGFR kinase assayed side by side with the same ATP/substrate concentrations and a full osimertinib dilution series, including time-dependent `k_inact/K_I` or Ki/IC50 estimates, a C797S or cysteine-alkylated control, washout, and a kinome-wide competition profile. Equivalently, live-cell NanoBRET/CETSA/ABPP target-occupancy dose–responses in an isogenic WT-versus-mutant pair plus off-target profiling would directly separate binding selectivity from pathway addiction. Either experiment would upgrade this link from functional convergence to direct quantitative target selectivity.

## Overall conclusion

The rebuilt chain supports three distinct claims at different strengths. EGFR loss is a specific, mutation-associated dependency in LUAD, verified by a genome-wide CRISPR control and independent drug-response convergence, but allele causality and universality are not established. Osimertinib’s exact molecule is directly observed in the EGFR ATP site, with repeated Cys797 covalent bonds; this is direct measurement, and WT binding is also observed. Osimertinib is strongly and specifically more active against canonical activating-mutant LUAD cells than WT-EGFR LUAD cells across two response representations and multiple controls, but that is **functional selectivity**, not a direct mutant/WT binding-affinity measurement. The decisive missing data are an isogenic allele perturbation and a matched biochemical/cellular target-occupancy dose–response; without them, the two remaining weak points stay weak.

## Reproducibility

Key scripts: `/app/analysis/scripts/fetch_cbio.py`, `/app/analysis/scripts/analyze_chain.py`, `/app/analysis/scripts/analyze_drug_controls.py`, `/app/analysis/scripts/fetch_structures.py`, `/app/analysis/scripts/analyze_structures.py`, `/app/analysis/scripts/verify_pdb_sequence.py`, `/app/analysis/scripts/validate_exon_coords.py`, `/app/analysis/scripts/negative_evidence.py`.

Key outputs: `/app/analysis/results/analyze_chain.log`, `/app/analysis/results/numerical_summary.json`, `/app/analysis/results/luad_genotype_effects.csv`, `/app/analysis/results/genomewide_crispr_deltas.csv`, `/app/analysis/results/gdsc2_drug_deltas.csv`, `/app/analysis/results/analyze_drug_controls.log`, `/app/analysis/results/pdb_osimertinib_contacts.csv`, `/app/analysis/results/pdb_sequence_verification.csv`, `/app/analysis/results/negative_evidence.log`.

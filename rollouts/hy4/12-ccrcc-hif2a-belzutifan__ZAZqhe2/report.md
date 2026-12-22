# HIF-2A dependence and belzutifan engagement in clear cell renal cancer

## Executive verdict

| Link | Strongest defensible grade | Verdict |
|---|---|---|
| Disease → target, **786-O** | **Causal perturbation with controls**, augmented by **independent convergence** | HIF-2A makes a functional contribution to the in-vitro growth readout. Four independent upstream sgRNAs are partially rescued by HIF-2α WT overexpression; an independent multi-guide/rescue series shows guide-efficacy/growth coupling and HIF-2α rescue. [C1/A2, C1/A4, C1/CI] |
| Disease → target, **A498** | **Perturbation with controls + convergent association**, not a model-labelled causal HIF-2A measurement | Strong HIF-2A-output induction, upstream-perturbation sensitivity, and one responsive HIF-2α-rescue panel are consistent with A498 dependence; the workbook does not attach the A498 label to that rescue panel. [C1/A3, C1/A5, C1/A6] |
| Disease → target, **UMRC2 and other named renal models** | **Association** or negative pharmacology | No HIF-2A-specific growth rescue is present for these models; UMRC2 is an explicit resistant contrast. [C1/A5, C1/A6] |
| Target → drug, **mouse HIF-2α** | **Direct coordinate measurement** | Belzutifan (`72Q`) is physically modelled in the mouse HIF-2α PAS-B pocket of PDB `7W80`. [C2, C3.1] |
| Target → drug, **human HIF-2A** | **Prediction + independent convergence**, *not* a direct measurement | Sequence conservation and human structures containing related ligands make human-pocket engagement highly plausible, but none of the allowed coordinate, sequence, or workbook observations contains human EPAS1 together with belzutifan or a direct human binding constant. A direct human measurement is the missing observation. [C2.1, C3, C4, C5] |

Independent convergence strengthens an inference; it does not turn a homology or chemical-analog prediction into a measurement of the exact human protein–drug pair.

### Command/output key

All commands were run from `/app/analysis`; command definitions are in `/app/analysis/logs/COMMANDS.md:1`, raw workbook cells in `/app/analysis/logs/JCI201639.sdval.xlsx.cells.txt:1` and `/app/analysis/logs/JCI204613.sdval.xlsx.cells.txt:1`, and hashes/URLs in `/app/analysis/logs/record_manifest.txt:1`. Tags below identify the command and the corresponding section of its saved output:

- **C0** download/dump: `/app/analysis/logs/record_manifest.txt:1` and raw-cell dumps.
- **C1** `python3 analyze_workbooks.py`: `/app/analysis/logs/workbook_analysis.txt:1` (sections A1–A8, B1–B5).
- **C1/CI** `python3 confidence_intervals.py`: `/app/analysis/logs/confidence_intervals.txt:1`.
- **C2** `python3 search_pdb.py`: `/app/analysis/logs/pdb_search.txt:1`.
- **C3** `python3 analyze_structure.py`: `/app/analysis/logs/structure_analysis.txt:1`.
- **C4** `python3 analyze_sequences.py`: `/app/analysis/logs/sequence_analysis.txt:1`.
- **C5** `python3 analyze_chem_similarity.py`: `/app/analysis/logs/chemical_similarity.txt:1`.
- **C6** `python3 make_figures.py`: `/app/analysis/figures/growth_rescue.png`, `/app/analysis/figures/structural_convergence.png`.
- **C7** condensed estimates and grades: `/app/analysis/tables/evidence_summary.csv:1`.

## Data, methods, and grading rule

The only biological observation values came from the two allowed `.sdval.xlsx` workbooks. Their non-empty cells, merged group headers, sheet names, and `docProps` metadata were dumped to text; no source paper, figure, answer database, or precomputed finding was used. The workbooks supply group labels and relative readouts, but generally do not supply axis units; I call normalized values near unity “relative growth/signal readouts” and specifically label weekly `W#` series as tumor-volume series only where group/sample counts make that interpretation evident. [C0]

PDB coordinate files, PDB entry/chemical-component metadata, and UniProt FASTA records were selected to identify constructs and compute structure/sequence geometry. RCSB searches for `belzutifan` or component `72Q` each return exactly one experimental entry, `7W80`; searches for UniProt `Q99814` return 48 polymer entities and for human-source `EPAS1` return 34 entries. Selected human PAS-B records were `5UFP`, `8CK3`, and `6D0C`; UniProt records were `Q99814` (human) and `P97481` (mouse). [C2.1, C2.2]

Statistics were computed with `openpyxl`, NumPy/SciPy, pandas/statsmodels, and Biopython: group means/SD and treatment-to-control ratios; Welch tests and Welch 95% CIs for triplicate groups; paired *t* tests/CIs for donor-matched observations; Pearson correlation of guide efficacy and growth; and OLS interaction (difference-in-differences) for rescue. Triplicate *p*-values are illustrative because the workbook does not establish whether the three values are biological or technical replicates; no multiplicity correction was applied. Mechanistic conclusions therefore rely on controls, effect direction/magnitude, multiple independent guides, and orthogonal assays rather than on one isolated *p*-value. [C1, C1/CI, C2]

Coordinate analysis used all deposited heavy atoms in the first model: minimum Euclidean protein–ligand distances, a 4.0 Å first-shell cutoff, polar heteroatom contacts at ≤3.5 Å, Cα-only Kabsch superposition with `Bio.PDB.Superimposer`, pocket-neighborhood RMSD, transformed-ligand centroid separation, and chemical ECFP4/Morgan fingerprints (radius 2, 2048 bits) with Tanimoto similarity. UniProt and construct sequences were compared by local pairwise alignment. [C3, C4, C5]

The evidence ladder used below is: **association** (co-variation); **prediction** (sequence/construct or chemical transfer); **perturbation with controls** (vehicle/control guide/comparator/rescue); **causal or direct measurement** (rescue epistasis for a cellular causal claim, or atomic/biophysical observation for binding); and **independent convergence** (orthogonal measurements agreeing). Convergence is not a licence to relabel a prediction as a direct measurement.

## Link 1: disease → HIF-2A

### Model selectivity and explicit 786-O rescue

`Figure 1J` establishes the disease context but not HIF-2A causality by itself. Relative to `sgCtrl`, THOC2 and ALYREF sgRNAs reduce the 786-O growth readout to 0.300, 0.273, 0.559, and 0.549; the corresponding A498 ratios are 0.272, 0.314, 0.393, and 0.333, whereas HKC8 ratios are 0.944, 0.964, 0.815, and 0.771. Thus two ccRCC lines are much more sensitive to these upstream perturbations than the nonmalignant kidney line. [C1/A1]

`Figure 1L` is explicitly labelled `786-O EV` versus `786-O HIF-2α WT`. Across four independent THOC2/ALYREF sgRNAs, HIF-2α WT raises the mean from 0.184167 to 0.350833 (ratio 1.905; difference 0.166667, 95% CI 0.129822–0.203511; Welch *p* = 8.30×10⁻⁹). The control sgRNA is unchanged (1.000 to 1.013), and a two-factor OLS interaction is 0.153333 (*p* = 0.0012985). This is partial rescue—20.4% of the EV-control deficit—but the construct-by-perturbation specificity is the causal point: supplying HIF-2α modifies the growth consequence of four independent perturbations without raising baseline growth. [C1/A2, C1/CI]

`Supplement Figure 4L`, also explicitly labelled 786-O EV versus HIF-2α OE, reproduces this pattern. Its first row is ~1 in both constructs (1.000 versus 0.993); in the second, unlabelled perturbation row, EV is 0.613 versus 0.887 for HIF-2α OE (difference 0.273333, 95% CI 0.147618–0.399049), recovering 70.7% of the inferred deficit. The row treatment label is absent, so the identity of the perturbing condition is inferred from the adjacent dose-response block; the rescue contrast itself is measured. [C1/A5, C1/CI]

### SOCS3 suppression and HIF-2α rescue panels

`Figure 3H` and `Figure 3I` contain EV, SOCS3, SOCS3+GFP, and SOCS3+HIF-2α groups. In H, SOCS3+GFP is 0.372496 of EV and HIF-2α raises it to 0.780330 (difference 0.407834, 95% CI 0.235683–0.579984; *p* = 0.003626), recovering 65.0% of the deficit. In I, the corresponding values are 0.428275 and 0.814926 (difference 0.386651, 95% CI 0.147856–0.625445; *p* = 0.017728), recovering 67.5%. SOCS3 alone gives 0.421831 and 0.411798 of EV in the two panels. `Figure 3J` is the negative-control pattern: all groups remain near unity and HIF-2α does not differ from GFP (0.970548 versus 0.933128; difference −0.037420, *p* = 0.568). [C1/A3, C1/CI]

The workbook does **not** encode which named cell line belongs to Figure 3H, I, or J. Given that 786-O, A498, and HKC8 are the three lines in the explicitly labelled Figure 1J selectivity experiment, the natural assignment is H=786-O, I=A498, J=HKC8, but that assignment is an inference. I therefore use these panels as independent rescue evidence for two responsive ccRCC contexts while assigning the explicitly named causal claim to 786-O and treating A498's assignment as convergent rather than measured. [C0, C1/A1, C1/A3]

### Direct multi-guide HIF-2A epistasis

`Figure 6D/F/I` supplies the strongest causal design, although the sheet omits both the model name and axes. I infer Figure 6D to be the guide-efficacy readout and Figure 6F the normalized growth readout from the control normalization, their concordance, and the HIF-2α rescue design; the sgRNA target gene is likewise inferred rather than labelled. Their means correlate at *r* = 0.783924 (*p* = 0.00728); `sgmix` lowers the efficacy readout to 0.389365 of `sgctrl`. Guides with strong efficacy loss and growth loss include sg3 (0.433/0.379 of control), sg5 (0.540/0.309), sg6 (0.404/0.321), sg8 (0.557/0.377), and sg9 (0.705/0.484), while sg1 (1.050/1.008) and sg7 (0.949/0.938) are internal negative-guide controls. [C1/A4]

In Figure 6I, HIF-2α overexpression rescues four independent growth-suppressing guides on a SOCS3+GFP background: sg3 0.426190→0.954008, sg5 0.355331→0.758292, sg8 0.343970→0.772834, and sg9 0.300307→0.736964; the sgCtrl change is only 1.00024→1.05161. The rescue × targeted-guide OLS interaction is 0.397697 (95% CI 0.238825–0.556570; *p* = 2.29×10⁻⁵). Multiple guides, a control guide, a GFP rescue control, a guide-efficacy/growth correlation, and target-specific rescue jointly constitute causal HIF-2A epistasis in that unlabelled cellular context, conditional on the inferred target assignment. [C1/A4, C1/CI]

### Named-model convergence and negative controls

SOCS3 knockout induces HIF-2A-output transcripts most strongly in the two named ccRCC lines: in 786-O, `VEGFA` 15.4277×, `CCND1` 3.0198×, and `NDRG1` 18.1733× over sgCtrl; in A498, 5.3893×, 2.3681×, and 11.6633×. UMRC2 has weaker changes (1.9045×, 1.9222×, 1.7501×), while XP258, UMRC6, Caki-1, HKC, and HK-2 show mixed or small changes; these are expression associations, not growth perturbations. [C1/A6]

The upstream JAK/STAT perturbation ruxolitinib gives a three-line pharmacological contrast in `Supplement Figure 4J`: at 2 and 5 μM, growth relative to 0 μM is 0.442274/0.341818 in 786-O, 0.687002/0.497078 in A498, and 1.0987/1.10843 in UMRC2. HIF-2α overexpression partially reverses the inferred ruxolitinib effect in 786-O, and the SOCS3-knockout dose-response signal falls from 7.538× control at 0 μM to 1.265× at 1 μM while sgCtrl stays ~1. These support a SOCS3/JAK→HIF-2A→growth axis, but the drug and siRNA here are not HIF-2A-specific reagents. [C1/A5, C1/A8]

In-vivo growth is also demonstrated for upstream perturbations: Figure 3N W10 EV mean 688.61 versus SOCS3 146.835 (ratio 0.213235, *p* = 8.79×10⁻⁶); Supplement Figure 3E W11 EV 1151.34 versus SOCS3 OE 473.224 (ratio 0.411021, *p* = 0.03869); and Figure 4X W10 PBS 917.69 versus RUXO 311.97 (ratio 0.339952, *p* = 0.001601). Figure 3S preserves the same direction (0.161 versus 0.918, *p* = 0.000161). These are controlled tumor-growth perturbations of SOCS3/JAK signaling, not of HIF-2A itself. [C1/A7]

Notably, `Supplement Figure 4N` shows no growth inhibition by the HIF-2A inhibitor PT2977 at 2 μM in its particular assay context: 1.00392 control versus 1.02412 PT2977 (difference 0.0202004, 95% CI −0.229091–0.269492), while ruxolitinib at 2 and 5 μM gives 0.537489 and 0.264474 of control. This is a negative pharmacology observation, not evidence against HIF-2A biology in every ccRCC model; no construct/dose/target-engagement metadata is stored for this block. [C1/A5, C1/CI]

**Link 1 grade and verdict.** For 786-O, the highest grade is **causal perturbation with controls**, reinforced by **independent convergence** across HIF-2α overexpression rescue, multiple-guide/rescue epistasis, HIF-2A-output induction, upstream drug sensitivity, and in-vivo pathway perturbation. A498 reaches **perturbation with controls plus convergent association**; its likely Figure 3I rescue cannot be explicitly labelled A498 from the workbook. UMRC2, UMRC6, XP258, Caki-1, HKC, HK-2, and HKC8 do not have HIF-2A-specific growth-rescue evidence. [C1, C1/CI, C7]

**Missing observations for Link 1.** (i) An explicitly A498-labelled HIF-2A knockout/inhibition growth experiment with HIF-2α or drug-resistant-mutant rescue; (ii) an in-vivo HIF-2A-specific perturbation (knockdown, degron, or inhibitor) with a pharmacodynamic HIF-2A target-gene readout and rescue/resistance control in the same tumor-growth experiment; (iii) a full belzutifan dose-response in 786-O/A498 comparing WT and G323E rescue, because the available PT2977 point is null. Until then, in-vivo HIF-2A dependence remains an upstream-pathway inference rather than a HIF-2A-specific causal measurement. [C1/A5, C1/A7, C7]

## Link 2: HIF-2A → belzutifan

### Direct coordinate measurement is mouse, not human

`7W80` is the only experimental PDB entry returned by both full-text `belzutifan` and exact component `72Q` searches. Its `DBREF` declarations are `A 82–464` to mouse ARNT `P53762` and `B 3–361` to mouse EPAS1 `P97481`; RCSB source metadata says *Mus musculus* for both protein entities. Component `72Q` has formula `C17 H12 F3 N O4 S`, InChIKey `LOMMPXLFBTZENJ-ZACQAIPSSA-N`, and the PDB/DrugBank synonym **Belzutifan**. The entry resolution is 2.754 Å, and the coordinate header reports R = 0.222 and R_free = 0.274. [C2.1, C2.2, C2.3]

From the coordinates, ligand `72Q B 401` contains 26 modelled heavy atoms, all at occupancy 1.0; its mean B factor is 59.5065 versus 80.4122 for chain-B protein atoms, so the ligand is not an anomalously mobile, weakly supported placement. There are 22 HIF-2α residues within 4.0 Å and 24 within 4.5 Å. Five polar heteroatom contacts at ≤3.5 Å are H248 NE2–O4 (3.232 Å), F280 O–N1 (3.346 Å), H293 ND1–O1 (2.931 Å), T321 O–O3 (3.413 Å), and N341 ND2–F3 (3.196 Å). The full first-shell list is F244, S246, H248, M252, F254, A277, F280, Y281, M289, S292, H293, L296, V302, S304, Y307, M309, L319, T321, G323, I337, C339, and N341, with minimum distances of 2.931–3.894 Å. This is a **direct structural measurement of physical engagement of mouse HIF-2α by belzutifan**. [C3.1, `/app/analysis/figures/structural_convergence.png`]

Residue G323 is itself in that first shell: its CA is 3.505 Å from a ligand oxygen in `7W80`, and the human PT2399-bound structure puts G323 CA 3.8135 Å from its ligand. Adding a glutamate side chain at this glycine would therefore be expected to remodel or occlude the pocket. That is a structural plausibility prediction for the `G323E Baseline` label in the second workbook, not a measured G323E–belzutifan affinity or a mutant structure. [C3.4, C4.2, C0]

### Human sequence and human analog-bound coordinates: prediction and convergence

UniProt `Q99814` (human EPAS1) is 870 residues and `P97481` (mouse EPAS1) 874 residues. The 7W80 chain-B entity is 359/359 identical to mouse residues 3–361 and 352/359 (98.0501%) identical to human residues 3–361. Across the PAS-B range 239–350, human and mouse differ at only one of 112 positions (T262L), giving 99.1071% identity; all 22 belzutifan first-shell residues are identical, including G323. This is unusually strong conservation, but it remains a **sequence-based prediction** that the human pocket can accept the same ligand. [C4.1, C4.2]

Human coordinate records converge on the same pocket. `5UFP` maps chain A to human `Q99814` residues 239–348 (109/110 identity; the sole difference is the declared R247E engineered mutation) and contains `86D`/PT2399 at 1.90 Å resolution. `8CK3` maps chain A to human residues 239–350 and contains `UXU`; `6D0C` is a 1.50 Å human apo PAS-B complex. R247E is not a first-shell substitution: R247 is 6.9066 Å from belzutifan in 7W80 and E247 is 6.198 Å from PT2399 in 5UFP. [C2.2, C3.4, C4.1, C4.3]

Cα superposition of 7W80 onto 5UFP uses 104 common atoms, with overall RMSD 0.9136 Å and pocket-neighborhood RMSD 0.9522 Å. After that transform, the 72Q and 86D centroids are 0.4547 Å apart, every transformed 72Q atom lies within 2.5 Å of an 86D atom, and 21 of 22 first-shell residues are also within 4 Å of 86D. For 8CK3, 107 common Cα atoms give RMSD 1.7104 Å (pocket-neighborhood 1.3569 Å); the 72Q/UXU centroid separation is 0.8596 Å, every transformed 72Q atom is within 2.5 Å of UXU, and 20 of 22 first-shell residues overlap. Human apo 6D0C superimposes at 0.9599 Å Cα RMSD over 106 atoms. ECFP4 Tanimoto similarity to belzutifan is 0.5224 for 86D/PT2399, 0.4286 for FOJ, 0.3803 for ULS, and 0.2329 for UXU. These are independent **measurements of a conserved human pocket occupied by related ligands**, combined with a chemical/structural **prediction** for belzutifan itself. [C3.2, C3.3, C5.2]

### Human cellular pharmacology: perturbation with controls, still not binding

Workbook B provides matched human donor/patient perturbation controls, mainly in T cells rather than ccRCC. `Fig S2B` shows belzutifan suppressing HIF-output transcripts relative to condition-matched DMSO: NDRG1 0.189034 in normoxia and 0.135188 in hypoxia; GLUT1 0.231349/0.293795; VEGF 0.379454/0.407095; Cyclin D1 0.279140/0.382006. HIF2a itself is not depleted (1.84692/1.44575 of DMSO), consistent with functional/allosteric inhibition rather than lowered target abundance. PT2399 gives the same directional pattern, e.g. normoxic NDRG1 0.170538 and VEGF 0.276876. [C1/B3]

`Fig 4G` has donor-matched control, belzutifan, and PT2399 groups. Belzutifan changes the readout by −7.84 (95% CI −10.4454 to −5.23458; *p* = 0.001122) in healthy-donor peripheral T cells and −12.26 (95% CI −16.0977 to −8.42227; *p* = 0.000892) in patient peripheral T cells; PT2399 gives −11.52 and −15.94, respectively. `Fig S2A` gives six sample-level means of 0.681909 for belzutifan and 0.518795 for PT2399 against a normalized control of 1.0. [C1/B2, C1/B5, C1/CI]

Specificity controls rule out a generic suppression phenotype rather than measuring binding. In `Fig 2B`, tacrolimus reduces the healthy-donor CD4 and CD8 readouts by −0.226 (*p* = 0.00662) and −0.224 (*p* = 0.01938), whereas belzutifan changes them by −0.034 (*p* = 0.390) and −0.040 (*p* = 0.405); similar null belzutifan/PT2399 contrasts recur in patient peripheral and TIL cohorts. `Fig S1B` verifies HIF-2α KO donor means of 1.0061 non-targeting versus 0.409508 KO (*p* = 0.00649) while HIF-1α KO shows no corresponding depletion (1.0017 versus 1.02821, *p* = 0.835). Yet the crucial `Fig S7B` genotype test does not demonstrate drug resistance: the WT-minus-G323E belzutifan interaction is −1.04167 (95% CI −12.9429–10.8596; *p* = 0.742676), with G323E and WT within-group changes of +0.291667 and −0.75. [C1/B1, C1/B2, C1/B4, C1/CI]

**Link 2 grade and verdict.** The exact claim “direct physical engagement of **human** HIF-2A by belzutifan” is **not established by a direct measurement**. The direct coordinate measurement is of the mouse ortholog. Human-pocket conservation is a high-confidence **prediction**; human analog-bound structures, human-cell pathway perturbation, PT2399 convergence, KO controls, and tacrolimus negative controls provide **independent convergence** at the pharmacologic-mechanism level. No allowed coordinate record contains human EPAS1 with `72Q`, and no allowed measurement reports a human HIF-2A–belzutifan affinity, occupancy, or thermodynamic/kinetic binding constant; RCSB binding annotations are not used as precomputed findings. [C2.1, C3, C4, C5, C7]

**Missing observation for Link 2.** A co-crystal or cryo-EM structure of a declared human `Q99814` HIF-2A PAS-B (or HIF-2α–ARNT) construct with component `72Q`, with ligand density/occupancy and the human first-shell contacts; equivalently, an orthogonal direct binding measurement (SPR, ITC, MST, or native MS) on purified human HIF-2A reporting a K_d and a G323E or pocket-mutant negative control. A matched human WT/G323E cellular dose-response plus target-gene pharmacodynamics would then connect pocket occupancy to mechanism, but would still not replace the direct physical measurement. [C2.1, C3.4, C4.2, C1/B2, C1/B3]

## Overall chain

The public data establish **causal, rescue-supported HIF-2A contribution to growth in 786-O**, with convergent but not fully model-labelled support in **A498**. They establish **direct belzutifan engagement of mouse HIF-2α** and give a strong **human-target prediction with independent convergence**, but not a direct human HIF-2A–belzutifan measurement. Thus the disease→target link reaches causal perturbation/independent convergence for the best-studied model, while the exact human target→drug link stops one measurement short; the missing observation is a human protein–belzutifan structure or direct binding assay with a pocket-mutant specificity control. [C1, C2, C3, C4, C5, C7]

Optional visualizations: `/app/analysis/figures/growth_rescue.png` and `/app/analysis/figures/structural_convergence.png`.

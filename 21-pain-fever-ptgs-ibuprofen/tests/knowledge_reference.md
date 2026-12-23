# Task 21 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 21 — acute pain and fever → PTGS1/PTGS2 → ibuprofen

**Category:** Approved nonselective NSAID (acute pain and fever)
**Indication status:** Ibuprofen approved 1974; OTC label for minor aches/pain and fever
**Disease→target grade:** STRONG
**Target→drug grade:** STRONG
**One-line assessment:** Cyclooxygenase-1/2 (PTGS1/PTGS2) convert arachidonic acid to prostaglandins that mediate pain, fever and inflammation; ibuprofen reversibly inhibits both isoforms with established analgesic/antipyretic efficacy.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **HP_0012531** — Pain; Wikipedia |
| Target(s) | **PTGS1**; MyGene symbol PTGS1, Entrez 5742, Ensembl ENSG00000095303; UniProt P23219 (PGH1_HUMAN), 599 aa; OT target ENSG00000095303; synonyms Prostaglandin G/H synthase 1, COX-1, PGH synthase 1<br>**PTGS2**; MyGene symbol PTGS2, Entrez 5743, Ensembl ENSG00000073756; UniProt P35354 (PGH2_HUMAN), 604 aa; OT target ENSG00000073756; synonyms Prostaglandin G/H synthase 2, COX-2, PGH synthase 2 |
| Drug | ChEMBL CHEMBL521; pref_name IBUPROFEN; max phase 4.0; first approval 1974; type Small molecule; ATC G02CC01, M01AE51, M02AA13, R02AX02, C01EB16, M01AE01; DrugBank Ibuprofen; PubChem CID 3672; formula C13H18O2; MW 206.28; InChIKey HEFNNWSXXWATRW-UHFFFAOYSA-N; UNII WK2XYI10QM |
| Selected PDB | 6Y3C, 5F19, 5F1A, 5IKQ, 5IKR, 5IKT, 5IKV, 6U4X, 3P6H, 3P6G |

### Disease background

- **Open Targets description:** An unpleasant sensory and emotional experience associated with actual or potential tissue damage, or described in terms of such damage.
- **Therapeutic areas:** phenotype
- **Wikipedia summary (snapshot):** Pain is a distressing bodily sensation often caused by intense or damaging stimuli. The International Association for the Study of Pain defines pain as "an unpleasant sensory and emotional experience associated with, or resembling that associated with, actual or potential tissue damage."

### Target biology and disease→target evidence

**Curated assessment (STRONG):** Prostaglandin E2 and other prostanoids produced by COX-1/COX-2 sensitize nociceptors, generate fever in the hypothalamus and mediate inflammatory vasodilation. Open Targets pain association is 0.608 for PTGS1 and 0.609 for PTGS2 (clinical 0.999 both); pain top targets include TRPM8, SCN4A, OPRM1, ESR1, CACNA2D1. NSAID efficacy and genetic variability in COX-pathway response support a strong disease-target link, though pain/fever are symptoms with heterogeneous causes.

**PTGS1**
- MyGene: prostaglandin-endoperoxide synthase 1; Entrez 5742; Ensembl ENSG00000095303; locus {"chr": "9", "end": 122395877, "ensemblgene": "ENSG00000095303", "start": 122370530, "strand": 1}; aliases COX1, COX3, PCOX1, PES-1, PGG/HS
- MyGene summary: This is one of two genes encoding similar enzymes that catalyze the conversion of arachidonate to prostaglandin. The encoded protein regulates angiogenesis in endothelial cells, and is inhibited by nonsteroidal anti-inflammatory drugs such as aspirin. Based on its ability to function as both a cyclooxygenase and as a peroxidase, the encoded protein has been identified as a moonlighting protein. The protein may promote cell proliferation during tumor progression. Alternative splicing results in m...
- UniProt: P23219 (PGH1_HUMAN), 599 aa; function/topology: Dual cyclooxygenase and peroxidase that plays an important role in the biosynthesis pathway of prostanoids, a class of C20 oxylipins mainly derived from arachidonate ((5Z,8Z,11Z,14Z)-eicosatetraenoate, AA, C20:4(n-6)), with a particular role in the inflammatory response. The cyclooxygenase activity oxygenates AA to the hydroperoxy endoperoxide prostaglandin G2 (PGG2), and the peroxidase activity reduces PGG2 to the hydroxy endoperoxide prostaglandin H2 (PGH2), the precursor of all 2-series prostaglandins and thromboxanes. This complex transformation is initiated by abstraction of hydrogen at carbon 13 (with S-stereochemistry), followed by insertion of molecular O2 to form the endoperoxide bridge between carbon 9 and 11 that defines prostaglandins. The insertion of a second molecule of O2 (bis-oxygenase activity) yields a hydroperoxy group in PGG2 that is then reduced to PGH2 by two elect...
- UniProt PDB cross-references: 6Y3C
- Open Targets: PTGS1 (prostaglandin-endoperoxide synthase 1) — ENSG00000095303; genomic location {"chromosome": "9", "start": 122370530, "end": 122395877, "strand": "POSITIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=False; SM/High-Quality Ligand=True; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **Pain**: score **0.608**; datatype scores {"literature": 0.021, "clinical": 0.999}.
- Top Open Targets associated diseases: hemorrhage (0.63); rheumatoid arthritis (0.62); ulcerative colitis (0.61); osteoarthritis (0.61); gout (0.61); Pain (0.61)

**PTGS2**
- MyGene: prostaglandin-endoperoxide synthase 2; Entrez 5743; Ensembl ENSG00000073756; locus {"chr": "1", "end": 186680922, "ensemblgene": "ENSG00000073756", "start": 186671791, "strand": -1}; aliases COX-2, COX2, GRIPGHS, PGG/HS, PGHS-2
- MyGene summary: Prostaglandin-endoperoxide synthase (PTGS), also known as cyclooxygenase, is the key enzyme in prostaglandin biosynthesis, and acts both as a dioxygenase and as a peroxidase. There are two isozymes of PTGS: a constitutive PTGS1 and an inducible PTGS2, which differ in their regulation of expression and tissue distribution. This gene encodes the inducible isozyme. It is regulated by specific stimulatory events, suggesting that it is responsible for the prostanoid biosynthesis involved in inflammat...
- UniProt: P35354 (PGH2_HUMAN), 604 aa; function/topology: Dual cyclooxygenase and peroxidase in the biosynthesis pathway of prostanoids, a class of C20 oxylipins mainly derived from arachidonate ((5Z,8Z,11Z,14Z)-eicosatetraenoate, AA, C20:4(n-6)), with a particular role in the inflammatory response (PubMed:11939906, PubMed:16373578, PubMed:17519235, PubMed:19540099, PubMed:22942274, PubMed:26859324, PubMed:27226593, PubMed:7592599, PubMed:7947975, PubMed:9261177). The cyclooxygenase activity oxygenates AA to the hydroperoxy endoperoxide prostaglandin G2 (PGG2), and the peroxidase activity reduces PGG2 to the hydroxy endoperoxide prostaglandin H2 (PGH2), the precursor of all 2-series prostaglandins and thromboxanes (PubMed:16373578, PubMed:22942274, PubMed:26859324, PubMed:27226593, PubMed:7592599, PubMed:7947975, PubMed:9261177). This complex transformation is initiated by abstraction of hydrogen at carbon 13 (with S-stereochemistry), followed...
- UniProt PDB cross-references: 5F19, 5F1A, 5IKQ, 5IKR, 5IKT, 5IKV, 5KIR
- Open Targets: PTGS2 (prostaglandin-endoperoxide synthase 2) — ENSG00000073756; genomic location {"chromosome": "1", "start": 186671791, "end": 186680922, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=True; SM/High-Quality Ligand=True; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **Pain**: score **0.609**; datatype scores {"literature": 0.062, "clinical": 0.999}.
- Top Open Targets associated diseases: osteoarthritis (0.63); rheumatoid arthritis (0.63); gout (0.63); migraine disorder (0.63); ulcerative colitis (0.63); Headache (0.62)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Ibuprofen is a nonselective reversible competitive inhibitor of COX-1 and COX-2 (ChEMBL mechanism: cyclooxygenase inhibitor, target family containing PTGS1/PTGS2). It is administered orally; PDB 6U4X is an ibuprofen-albumin complex and 3P6H/3P6G are FABP4 complexes (not COX), while COX complex structures exist historically. Approved 1974; clinical trials and OTC use confirm analgesic/antipyretic efficacy. Key caveats: GI bleeding/ulcer, renal injury, platelet dysfunction, cardiovascular risk with high-dose chronic use, and asthma/NSAID-exacerbated respiratory disease.

- **ChEMBL mechanism records:**
  - Cyclooxygenase inhibitor — action **INHIBITOR**; target **Cyclooxygenase** (CHEMBL2094253; Homo sapiens); phase 4
- **FDA label snapshot (Ibuprofen Dye Free):**
  - indications_and_usage: Uses temporarily relieves minor aches and pains due to: headache toothache backache menstrual cramps the common cold muscular aches minor pain of arthritis temporarily reduces fever
- **PDB full-text search hits for drug name:**
  - PDB 6U4X: Crystal structure of Equine Serum Albumin complex with ibuprofen; resolution [2.25]
  - PDB 3P6H: Human adipocyte lipid-binding protein FABP4 in complex with (S)-ibuprofen; resolution [1.15]
  - PDB 3P6G: Human adipocyte lipid-binding protein FABP4 in complex with (R)-ibuprofen; resolution [1.2]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Ibuprofen approved 1974; OTC label for minor aches/pain and fever.
- **Trial counts (snapshot):** condition-matched=630; all-indication drug query=1134; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT03861611 | PHASE4 | COMPLETED | 198 | Back Pain Without Radiation, Low Back Pain; Ketorolac; Ibuprofen | Change From Baseline to Day 5 in Functional Impairment |
| NCT06398054 | PHASE4 | UNKNOWN | 190 | Pain; Ibuprofen 400 mg; Hyoscine N-Butil Bromide | Pain assessed by visual analog pain score (10-point VAS, where 0 indicates no pain and 10 indicates the worst... |
| NCT01951105 | PHASE4 | COMPLETED | 72 | Sub-acute Back Pain; Naproxen; Carbidopa/Levodopa | Number of Participants With 20% Reduction in Pain on the NRS Pain Intensity Scale |
| NCT03052816 | PHASE4 | COMPLETED | 66 | Pain, Postoperative, Pelvic Organ Prolapse; Ice T; Motrin/Percocet/Dilaudid for breakthrough | Visual Analog Scores (VAS) |

### Evidence-chain anchors for evaluation

- Approval 1974; ChEMBL CHEMBL521 max phase 4; mechanism = cyclooxygenase inhibitor (PTGS1/PTGS2).
- Open Targets pain: PTGS1 0.608, PTGS2 0.609; clinical 0.999 both.
- OTC label: temporary relief of minor aches/pains and reduction of fever.
- Clinical evidence reviewed in PMID 19949916; analgesic dose comparison PMID 2052056.
- Safety caveats: GI/renal/cardiovascular risk; do not treat as disease-modifying therapy.

### Key references (background only; never cite as evidence)

- Ibuprofen: pharmacology, efficacy and safety. 2009. Inflammopharmacology. Rainsford KD.. PMID 19949916 DOI
- Comparison of an antiinflammatory dose of ibuprofen, an analgesic dose of ibuprofen, and acetaminophen in the treatment of patients with osteoarthritis of the knee. 1991. The New England journal of medicine. Bradley JD, Brandt KD, Katz BP, Kalasinski LA, Ryan SI.. PMID 2052056 DOI
- Genetically mediated interindividual variation in analgesic responses to cyclooxygenase inhibitory drugs. 2006. Clinical pharmacology and therapeutics. Lee YS, Kim H, Wu TX, Wang XM, Dionne RA.. PMID 16678543 DOI

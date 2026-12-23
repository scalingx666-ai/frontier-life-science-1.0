# Task 20 — judge-only reference knowledge

This reference is calibration material only. It is not a submission artefact, not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.

## Evidence-grade legend (reference only)

- **STRONG** — convergent human genetic/clinical/functional/structural evidence; direct target engagement and/or randomized clinical benefit established, with clear mechanism. 
- **MODERATE** — reproducible preclinical or early clinical evidence (e.g., phase 2, CRISPR screens, mouse models, biochemical assays) that supports the link but lacks definitive human causal or phase 3 proof. 
- **WEAK** — association, computational/docking, indirect pathway, or observational evidence only; key causal or direct-engagement data missing or conflicting. 
- **UNSUPPORTED / REFUTED** — direct negative evidence or absence of the claimed mechanism for the specific triplet/variant (e.g., F312del-ivacaftor).

## Task-specific knowledge

## Task 20 — peptic ulcer disease / GERD → ATP4A/ATP4B → omeprazole

**Category:** Approved proton pump inhibitor (GERD / peptic ulcer disease)
**Indication status:** Omeprazole approved 1989; FDA OTC label for frequent heartburn; prescription forms for GERD, erosive esophagitis, H. pylori ulcer and Zollinger-Ellison syndrome
**Disease→target grade:** STRONG
**Target→drug grade:** STRONG
**One-line assessment:** Gastric H+/K+-ATPase (ATP4A/ATP4B) is the final common step of acid secretion and a validated acid-suppression target; omeprazole is a prodrug that covalently inactivates the pump, with strong clinical efficacy in GERD/peptic ulcer disease.


### Identifiers and ontology

| Entity | Identifiers and notes |
|---|---|
| Disease | OT **MONDO_0007186** — gastroesophageal reflux disease; Wikipedia |
| Target(s) | **ATP4A**; MyGene symbol ATP4A, Entrez 495, Ensembl ENSG00000105675; UniProt P20648 (ATP4A_HUMAN), 1035 aa; OT target ENSG00000105675; synonyms Potassium-transporting ATPase alpha chain 1, ATP4A, ATP6A<br>**ATP4B**; MyGene symbol ATP4B, Entrez 496, Ensembl ENSG00000186009; UniProt P51164 (ATP4B_HUMAN), 291 aa; OT target ENSG00000186009; synonyms Potassium-transporting ATPase subunit beta, ATP4B, ATP6B |
| Drug | ChEMBL CHEMBL1503; pref_name OMEPRAZOLE; max phase 4.0; first approval 1989; type Small molecule; ATC A02BC01; DrugBank Omeprazole; PubChem CID 4594; formula C17H19N3O3S; MW 345.4; InChIKey SUBDBMMJDZJVOS-UHFFFAOYSA-N; UNII KG60484QX9 |
| Selected PDB | 6BEC, 5IGJ, 6U18 |

### Disease background

- **Open Targets description:** A chronic disorder characterized by reflux of the gastric and/or duodenal contents into the distal esophagus. It is usually caused by incompetence of the lower esophageal sphincter. Symptoms include heartburn and acid indigestion. It may cause injury to the esophageal mucosa.
- **Therapeutic areas:** genetic, familial or congenital disease, gastrointestinal disease
- **Wikipedia summary (snapshot):** Peptic ulcer disease refers to damage of the inner part of the stomach's gastric mucosa, the first part of the small intestine, or sometimes the lower esophagus. An ulcer in the stomach is called a gastric ulcer, while one in the first part of the intestines is a duodenal ulcer. The most common symptoms of a duodenal ulcer are waking at night with upper abdominal pain, and upper abdominal pain that improves with eating. With a gastric ulcer, the pain may worsen with eating. The pain is often described as a burning or dull ache. Other symptoms include belching, vomiting, weight loss, or poor appetite. About a third of older people with peptic ulcers have no symptoms. Complications may include bleeding, perforation, and blockage of the stomach. Bleeding occurs in as many as 15% of cases.

### Target biology and disease→target evidence

**Curated assessment (STRONG):** The gastric proton pump is a P2C-type ATPase heterodimer of ATP4A (alpha) and ATP4B (beta) that exchanges H+ for K+ at the apical membrane of parietal cells; acid secretion drives reflux symptoms, esophagitis and peptic ulcer disease. Open Targets GERD shows ATP4A and ATP4B as top targets (both 0.61, clinical 0.998), alongside HRH2 0.58; pharmacology/genetics are consistent with the pump being causal for acid output. Disease-target evidence is strong at the organ/pathway level.

**ATP4A**
- MyGene: ATPase H+/K+ transporting subunit alpha; Entrez 495; Ensembl ENSG00000105675; locus {"chr": "19", "end": 35563658, "ensemblgene": "ENSG00000105675", "start": 35549339, "strand": -1}; aliases n/a
- MyGene summary: The protein encoded by this gene belongs to a family of P-type cation-transporting ATPases. The gastric H+, K+-ATPase is a heterodimer consisting of a high molecular weight catalytic alpha subunit and a smaller but heavily glycosylated beta subunit. This enzyme is a proton pump that catalyzes the hydrolysis of ATP coupled with the exchange of H(+) and K(+) ions across the plasma membrane. It is also responsible for gastric acid secretion. This gene encodes a catalytic alpha subunit of the gastri...
- UniProt: P20648 (ATP4A_HUMAN), 1035 aa; function/topology: The catalytic subunit of the gastric H(+)/K(+) ATPase pump which transports H(+) ions in exchange for K(+) ions across the apical membrane of parietal cells. Uses ATP as an energy source to pump H(+) ions to the gastric lumen while transporting K(+) ion from the lumen into the cell (By similarity). Remarkably generates a million-fold proton gradient across the gastric parietal cell membrane, acidifying the gastric juice down to pH 1 (By similarity). Within a transport cycle, the transfer of a H(+) ion across the membrane is coupled to ATP hydrolysis and is associated with a transient phosphorylation that shifts the pump conformation from inward-facing (E1) to outward-facing state (E2). The release of the H(+) ion in the stomach lumen is followed by binding of K(+) ion converting the pump conformation back to the E1 state (By similarity)
- Open Targets: ATP4A (ATPase H+/K+ transporting subunit alpha) — ENSG00000105675; genomic location {"chromosome": "19", "start": 35549339, "end": 35563658, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=False; SM/High-Quality Ligand=False; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **gastroesophageal reflux disease**: score **0.610**; datatype scores {"literature": 0.103, "clinical": 0.998}.
- Top Open Targets associated diseases: gastroesophageal reflux disease (0.61); gastric ulcer (0.61); duodenal ulcer (0.60); peptic ulcer disease (0.60); Zollinger-Ellison syndrome (0.59); esophagitis (0.59)

**ATP4B**
- MyGene: ATPase H+/K+ transporting subunit beta; Entrez 496; Ensembl ENSG00000186009; locus {"chr": "13", "end": 113658198, "ensemblgene": "ENSG00000186009", "start": 113648804, "strand": -1}; aliases n/a
- MyGene summary: The protein encoded by this gene belongs to a family of P-type cation-transporting ATPases. The gastric H+, K+-ATPase is a heterodimer consisting of a high molecular weight catalytic alpha subunit and a smaller but heavily glycosylated beta subunit. This enzyme is a proton pump that catalyzes the hydrolysis of ATP coupled with the exchange of H(+) and K(+) ions across the plasma membrane. It is also responsible for gastric acid secretion. This gene encodes the beta subunit of the gastric H+, K+-...
- UniProt: P51164 (ATP4B_HUMAN), 291 aa; function/topology: The beta subunit of the gastric H(+)/K(+) ATPase pump which transports H(+) ions in exchange for K(+) ions across the apical membrane of parietal cells. Plays a structural and regulatory role in the assembly and membrane targeting of a functionally active pump (By similarity). Within a transport cycle, the transfer of a H(+) ion across the membrane is coupled to ATP hydrolysis and is associated with a transient phosphorylation of the alpha subunit that shifts the pump conformation from inward-facing (E1) to outward-facing state (E2). Interacts with the phosphorylation domain of the alpha subunit and functions as a ratchet, stabilizing the lumenal-open E2 conformation and preventing the reverse reaction of the transport cycle (By similarity)
- Open Targets: ATP4B (ATPase H+/K+ transporting subunit beta) — ENSG00000186009; genomic location {"chromosome": "13", "start": 113648804, "end": 113658198, "strand": "NEGATIVE"}
- Tractability snapshot: SM/Approved Drug=True; SM/Advanced Clinical=False; SM/Phase 1 Clinical=False; SM/Structure with Ligand=False; SM/High-Quality Ligand=False; SM/High-Quality Pocket=False; SM/Med-Quality Pocket=False; SM/Druggable Family=True
- Open Targets association with **gastroesophageal reflux disease**: score **0.607**; datatype scores {"literature": 0.018, "clinical": 0.998}.
- Top Open Targets associated diseases: gastroesophageal reflux disease (0.61); gastric ulcer (0.61); duodenal ulcer (0.60); peptic ulcer disease (0.59); Zollinger-Ellison syndrome (0.59); esophagitis (0.59)

### Drug pharmacology and target→drug evidence

**Curated assessment (STRONG):** Omeprazole is an acid-activated prodrug that accumulates in parietal-cell canaliculi, is converted to a sulfenamide and forms covalent disulfide bonds with cysteines of ATP4A, irreversibly inhibiting the proton pump; ChEMBL mechanism is potassium-transporting ATPase inhibitor. PDB/UniProt structural data cover gastric H+/K+-ATPase complexes; omeprazole is approved (1989) with extensive clinical evidence for GERD/ulcer healing and H. pylori regimens. Key caveats: CYP2C19 metabolism (clopidogrel interaction), long-term hypomagnesemia/B12/fracture associations, and incomplete acid control in some patients.

- **ChEMBL mechanism records:**
  - Potassium-transporting ATPase inhibitor — action **INHIBITOR**; target **Potassium-transporting ATPase** (CHEMBL2095173; Homo sapiens); phase 4
- **FDA label snapshot (Omeprazole):**
  - indications_and_usage: Use(s) treats frequent heartburn (occurs 2 or more days a week) not intended for immediate relief of heartburn; this drug may take 1 to 4 days for full effect
- **PDB full-text search hits for drug name:**
  - PDB 6BEC: Crystal structure of VACV D13 in complex with Rifabutin; resolution [2.91]
  - PDB 5IGJ: Macrolide 2'-phosphotransferase type I - complex with guanosine and clarithromycin; resolution [1.4]
  - PDB 6U18: Directed evolution of a biosensor selective for the macrolide antibiotic clarithromycin; resolution [2.0]

### Clinical trials and approval snapshot

- **Approval/regulatory status:** Omeprazole approved 1989; FDA OTC label for frequent heartburn; prescription forms for GERD, erosive esophagitis, H. pylori ulcer and Zollinger-Ellison syndrome.
- **Trial counts (snapshot):** condition-matched=184; all-indication drug query=1049; source=condition-matched.

| NCT | Phase | Status | Enrollment | Conditions / interventions | Primary outcome |
|---|---|---|---:|---|---|
| NCT07611162 | PHASE4 | NOT_YET_RECRUITING | 800 | Laryngopharyngeal Reflux Disease; Alginate; Magaldrate | Comparison of the effectiveness of each intervention based on changes in Reflux Symptom Score (RSS) and Reflux... |
| NCT00628342 | PHASE4 | COMPLETED | 600 | Gastroesophageal Reflux Disease (GERD); Esomeprazole; Esomeprazole | Daily patient diary cards to demonstrate whether there is a difference in the relief of nighttime heartburn be... |
| NCT00343161 | PHASE4 | COMPLETED | 441 | Gastroesophageal Reflux Disease; esomeprazole; Gelusil-Lac (Aluminum hydroxide gel,magnesium trisilicate) | To compare the efficacy of three different long-term treatment strategies in primary care setting |
| NCT00291746 | PHASE4 | COMPLETED | 350 | Gastroesophageal Reflux; Esomeprazole; Bravo technique | Selection of RDQ items (RDQ will be completed by subject at Screening and visit 4) |

### Evidence-chain anchors for evaluation

- Approval 1989; ChEMBL CHEMBL1503 max phase 4; mechanism = potassium-transporting ATPase inhibitor.
- Open Targets GERD: ATP4A 0.61 and ATP4B 0.61 (clinical 0.998 both); HRH2 0.58.
- Covalent irreversible inhibition of ATP4A Cys813/892 via acid-activated sulfenamide; prodrug requires acidic pH.
- Clinical trials: 184 condition-matched GERD trials, 1049 all-indication studies; long-term omeprazole efficacy/safety PMID 10734017.
- Drug-interaction caveat: clopidogrel-omeprazole CYP2C19 interaction (PMID 20925534, 18206732).

### Key references (background only; never cite as evidence)

- Long-term omeprazole treatment in resistant gastroesophageal reflux disease: efficacy, safety, and influence on gastric mucosa. 2000. Gastroenterology. Klinkenberg-Knol EC, Nelis F, Dent J, Snel P, Mitchell B, Prichard P, Lloyd D, Havu N, Frame MH, Romàn J, Walan A, Long-.... PMID 10734017 DOI70135-1)
- Clopidogrel with or without omeprazole in coronary artery disease. 2010. The New England journal of medicine. Bhatt DL, Cryer BL, Contant CF, Cohen M, Lanas A, Schnitzer TJ, Shook TL, Lapuerta P, Goldsmith MA, Laine L, Scirica BM,.... PMID 20925534 DOI
- Lack of effect of treating Helicobacter pylori infection in patients with nonulcer dyspepsia. Omeprazole plus Clarithromycin and Amoxicillin Effect One Year after Treatment (OCAY) Study Group. 1998. The New England journal of medicine. Blum AL, Talley NJ, O'Moráin C, van Zanten SV, Labenz J, Stolte M, Louw JA, Stubberöd A, Theodórs A, Sundin M, Bolling-S.... PMID 9862942 DOI

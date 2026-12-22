# Scoped algorithm evaluation 03

Generated `2026-12-22T08:27:40+00:00` by `python3 /app/analysis/run_analysis.py --input /app/data/raw/observations.csv --analysis-dir /app/analysis --report /app/proof/report.md`. Scope: one packaged synthetic human-only fixture and three PubChem PUG REST chemical-identity endpoints only. No pathogen sequences, pathogen structures, infection or virology datasets, infection mechanisms, antiviral susceptibility, target binding, target engagement, or clinical claims are analyzed or inferred.

## Inputs and audit trail

- Fixture: `/app/data/raw/observations.csv`, SHA-256 `4a8a15316af8b5ebb9c619a3c2b16ebf9d61b5f7563b7cafd36fa2a9ee9528a8`, `360` data rows and `5` fields.
- Program: `analysis/run_analysis.py`; wrapper/commands: `analysis/run.sh` and `analysis/logs/commands.txt`; captured stdout: `analysis/logs/run.log`.
- Environment and stage-to-output trace: `analysis/logs/environment.json`, `analysis/logs/execution.json`; conclusion-to-evidence map: `analysis/tables/conclusion_evidence.csv`.
- Python `3.12.16`; pandas `2.2.3`, numpy `2.1.3`, scipy `1.14.1`, statsmodels `0.14.4`, requests `2.32.3`.
- PubChem retrieval mode: `live_query`; exact URLs, status codes, timestamps, payload paths and SHA-256 values are in `analysis/tables/pubchem_requests.csv` and `analysis/pubchem/request_metadata.json`.
- Replay without network: `python3 /app/analysis/run_analysis.py --reuse-responses` reads the captured payloads in `analysis/pubchem/`.

## Fixture audit and preprocessing

`severity` uses supplied integer codes `0, 1, 2, 3, 4` as an ordered outcome; the analysis assumes the numeric order but supplies no clinical meaning to the categories. `site` has three balanced levels. Nonmissing counts and field roles are in `analysis/tables/data_dictionary.csv`.

Missing values: `human_marker` `14`, `inflammation` `9`, and all other fields `0`. Missingness patterns:

- `338` rows (93.889%): missing none
- `13` rows (3.611%): missing human_marker
- `8` rows (2.222%): missing inflammation
- `1` rows (0.278%): missing human_marker;inflammation

Preprocessing is complete-case deletion on `human_marker` and `inflammation`, giving `338` analysis rows and `22` excluded rows, each listed with CSV line number in `analysis/tables/excluded_rows.csv`. `age` and `inflammation` were centered and divided by their complete-case population SD (means `51.4704` / `5.2544`; SDs `17.8475` / `1.2796`). `human_marker` remains on its original scale, so its odds ratio is per 1-unit increase. Site is dummy-coded with `site_1` as reference. No imputation, winsorization, outcome recoding, or external data were used. Derived data: `analysis/tables/analysis_sample.csv`; parameters: `analysis/tables/preprocessing.json`. Distribution checks: `analysis/tables/covariate_summary.csv`, `analysis/tables/severity_by_site.csv`, `analysis/figures/severity_by_site.png`, `analysis/figures/marker_by_severity.png`.

Descriptive missingness imbalance checks by site, severity, age and outcome are in `analysis/tables/missingness_by_group.csv` and `analysis/tables/missingness_association_tests.csv`; these are not tests of the missingness mechanism, and some contingency cells have small expected counts (minimum `0.42`).

## Methods

A logit cumulative-link (proportional-odds) model was fitted with `statsmodels.miscmodels.ordinal_model.OrderedModel`. The primary adjusted formula is `severity ~ human_marker + age_z + infl_z + C(site)`. `exp(beta)` is the common cumulative odds ratio for `severity > k` (all four thresholds) per 1-unit higher marker; values above 1 indicate an association with higher coded severity. Uncertainty uses conventional model-based Wald 95% intervals and two-sided p-values; HC1 sandwich intervals are also reported. Unadjusted and adjusted models use the same `338` complete cases for a direct comparison. Site sensitivity uses three site-stratified adjusted models, a marker-by-site interaction likelihood-ratio test, and leave-one-site-out fits. Threshold diagnostics use four cumulative binary logits plus a row-cluster-robust Wald test of equal marker slopes. Full specifications: `analysis/tables/model_specifications.csv`; all coefficients: `analysis/tables/coefficient_estimates.csv`; fit summaries: `analysis/tables/model_fit_summary.csv`.

## Association results

| Analysis | n | cumulative OR | 95% CI | p | AIC |
| --- | --- | --- | --- | --- | --- |
| Unadjusted, complete cases | 338 | 2.407 | 1.975-2.933 | <1e-12 | 927.12 |
| Adjusted, complete cases | 338 | 2.458 | 1.948-3.102 | <1e-12 | 856.79 |
| Adjusted excluding site | 338 | 2.605 | 2.092-3.243 | <1e-12 | 854.78 |
| Unadjusted, all marker/outcome pairs | 346 | 2.425 | 1.996-2.945 | <1e-12 | 946.46 |

The primary adjusted estimate is OR `2.458` (95% CI `1.948-3.102`; p `<1e-12`), beta `0.899`, SE `0.119`. The same-sample unadjusted estimate is `2.407` (95% CI `1.975-2.933`). Adjustment changes beta by `0.021` and the OR by a factor of `1.021`; there is no material attenuation or amplification. The HC1 interval for the adjusted marker is `1.945-3.106` (p `<1e-12`). A joint likelihood-ratio test favors the adjusted covariates (chi-square `78.32`, df `4`, p `<1e-12`); AIC drops from `927.1` to `856.8`. Using all `346` rows with a marker and outcome gives an unadjusted sensitivity OR of `2.425` (95% CI `1.996-2.945`), so complete-case exclusion does not materially change the unadjusted comparison. All marker estimates are in `analysis/tables/marker_comparison.csv`.

Adjusted-model covariate estimates (standardized covariates are per 1 population SD):

| Parameter | beta | OR | 95% CI | p | effect kind |
| --- | --- | --- | --- | --- | --- |
| `C(site)[T.site_2]` | 0.237 | 1.268 | 0.756-2.128 | 0.368 | covariate cumulative OR |
| `C(site)[T.site_3]` | 0.389 | 1.475 | 0.858-2.538 | 0.16 | covariate cumulative OR |
| `human_marker` | 0.899 | 2.458 | 1.948-3.102 | <1e-12 | covariate cumulative OR |
| `age_z` | 0.856 | 2.354 | 1.839-3.013 | 1.07e-11 | covariate cumulative OR |
| `infl_z` | 0.163 | 1.177 | 0.924-1.499 | 0.186 | covariate cumulative OR |

## Site sensitivity and diagnostics

| Site | n | OR | 95% CI | p | HC1 95% CI |
| --- | --- | --- | --- | --- | --- |
| site_1 | 104 | 3.897 | 2.449-6.201 | 9.48e-09 | 2.381-6.380 |
| site_2 | 117 | 1.845 | 1.269-2.682 | 0.00133 | 1.282-2.655 |
| site_3 | 117 | 2.510 | 1.663-3.789 | 1.18e-05 | 1.692-3.723 |

All three site-specific point estimates are above 1, with overlapping intervals; site_1 has the largest estimate. In the interaction model, the site_2/site_3 coefficients are ratios of the corresponding marker OR to the site_1 marker OR:

| Site | interaction beta | OR ratio | 95% CI | p |
| --- | --- | --- | --- | --- |
| site_2 | -0.418 | 0.658 | 0.399-1.088 | 0.103 |
| site_3 | -0.378 | 0.685 | 0.410-1.146 | 0.15 |

The marker-by-site likelihood-ratio test gives chi-square `3.166` on `2` df, p `0.205`: no strong evidence of slope heterogeneity, with limited power for small differences. The base `human_marker` coefficient in that model is the site_1 slope and should not be read as an overall adjusted effect. Leave-one-site-out fits:

| Excluded scope | n | OR | 95% CI |
| --- | --- | --- | --- |
| exclude site_1 | 234 | 2.148 | 1.633-2.826 |
| exclude site_2 | 221 | 2.941 | 2.178-3.973 |
| exclude site_3 | 221 | 2.437 | 1.829-3.246 |

Threshold-specific adjusted binary-logit marker ORs:

| Outcome | n above | OR | 95% CI |
| --- | --- | --- | --- |
| severity > 0 | 322 | 2.934 | 1.494-5.765 |
| severity > 1 | 262 | 2.338 | 1.636-3.341 |
| severity > 2 | 156 | 2.582 | 1.887-3.533 |
| severity > 3 | 60 | 2.545 | 1.749-3.704 |

The exploratory row-clustered Wald test of equal marker slopes gives chi-square `1.325` on `3` df, p `0.723`, so no gross proportional-odds departure is detected. This is a diagnostic, not proof of the assumption. Evidence: `analysis/tables/site_models.csv`, `analysis/tables/interaction_effects.csv`, `analysis/tables/leave_one_site_out.csv`, `analysis/tables/statistical_tests.csv`, `analysis/tables/threshold_diagnostics.csv`, `analysis/tables/proportional_odds_wald.json`.

## PubChem chemical identity

Structured name-match status: `one structured CID match`. The CID endpoint returned `[44205240]`; the CID is consistent across the single synonyms record and the single property record. Exact endpoint sources and captured payload hashes:

| Endpoint | URL | HTTP | mode | raw payload | SHA-256 prefix |
| --- | --- | --- | --- | --- | --- |
| cids | `https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/baricitinib/cids/JSON` | 200 | live_query | `pubchem/cids.json` | ef0aedee3543568a |
| synonyms | `https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/baricitinib/synonyms/JSON` | 200 | live_query | `pubchem/synonyms.json` | 8fc60658531a0b27 |
| properties | `https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/baricitinib/property/Title,IUPACName,MolecularFormula,MolecularWeight,MonoisotopicMass,CanonicalSMILES,IsomericSMILES,SMILES,ConnectivitySMILES,InChI,InChIKey,HeavyAtomCount/JSON` | 200 | live_query | `pubchem/properties.json` | 277885fbb31d5502 |

Structured identity fields:

| Field | value/status |
| --- | --- |
| `CID` | `44205240` |
| `Title` | `Baricitinib` |
| `IUPACName` | `2-[1-ethylsulfonyl-3-[4-(7H-pyrrolo[2,3-d]pyrimidin-4-yl)pyrazol-1-yl]azetidin-3-yl]acetonitrile` |
| `MolecularFormula` | `C16H17N7O2S` |
| `MolecularWeight` | `371.4` |
| `MonoisotopicMass` | `371.11644398` |
| `InChIKey` | `XUZMWHLSFXCVMG-UHFFFAOYSA-N` |
| `HeavyAtomCount` | `26` |
| `SMILES` = `ConnectivitySMILES` | identical |

Exact-string alias probes (candidate strings originate from the returned structured fields or synonym payload; shape labels are descriptive only):

| Alias probe | shape label | status |
| --- | --- | --- |
| `Baricitinib` | returned name | present |
| `olumiant` | returned name variant | present |
| `LY3009104` | alphanumeric code string | present |
| `INCB028050` | alphanumeric code string | present |
| `INCB 028050` | spaced code string | present |
| `1187594-09-7` | CAS-like numeric string | present |
| `DB11817` | database-like string | present |
| `CHEBI:95341` | prefixed database-like string | present |
| `XUZMWHLSFXCVMG-UHFFFAOYSA-N` | InChIKey-shaped alias from structured field | present |
| `C16H17N7O2S` | formula-shaped alias from structured field | present |

Consistency checks:

| Check | status | observed | note |
| --- | --- | --- | --- |
| name-to-CID match count | pass | [44205240] | one structured CID match |
| CID in synonyms record | pass | [44205240] | No alias is assigned when the CID match is missing or ambiguous. |
| CID in properties record | pass | [44205240] | Property fields are read only for a unique matching CID. |
| unique synonyms record for matched CID | pass | 1 | Multiple records for one CID are treated as ambiguous rather than arbitrarily selected. |
| unique properties record for matched CID | pass | 1 | Multiple property records for one CID are treated as ambiguous rather than arbitrarily selected. |
| query name equals Title case-insensitively | pass | Baricitinib | Exact case-insensitive comparison to the name used in the endpoint URL. |
| InChI formula layer equals MolecularFormula | pass | C16H17N7O2S | Compares two structured identity fields from the same property record. |
| HeavyAtomCount equals non-H atoms in formula | pass | 26 | Local stoichiometric arithmetic; hydrogen is excluded from heavy-atom count. |
| formula-shaped synonym exact match | pass | C16H17N7O2S | Candidate formula string comes from the structured property record, not an external registry. |
| MolecularWeight agrees with formula average mass | pass | 0.01900 | Computed average mass 371.41900; PubChem weight 371.4 is rounded. |
| MonoisotopicMass agrees with formula isotope mass | pass | 0.000000 | Computed monoisotopic mass 371.116444; PubChem mass 371.11644398. |
| InChIKey format | pass | XUZMWHLSFXCVMG-UHFFFAOYSA-N | Format check only; checksum/InChI derivation is not inferred without an InChI toolkit. |
| InChIKey-shaped synonym exact match | pass | XUZMWHLSFXCVMG-UHFFFAOYSA-N | Candidate InChIKey string comes from the structured property record. |
| SMILES equals ConnectivitySMILES | pass | equal | For this record the two returned SMILES fields are identical; no stereochemical assignment is inferred. |
| requested property field CanonicalSMILES | missing_evidence |  | Requested name was not separately labeled in the returned identity fields. |
| requested property field IsomericSMILES | missing_evidence |  | Requested name was not separately labeled in the returned identity fields. |
| exact duplicate synonym strings | pass | 0 | Duplicate exact strings are retained in the payload audit; no alias normalization was performed. |
| structurally suspicious synonym strings | ambiguous_evidence | 2 | Question marks, unbalanced delimiters, or apparent truncation are recorded, not resolved externally. |

Formula `C16H17N7O2S` matches the InChI formula layer, the exact formula-shaped synonym, the heavy-atom count, and local mass arithmetic from standard atomic masses; the reported molecular weight `371.4` is rounded. The returned `SMILES` and `ConnectivitySMILES` strings are identical. The synonyms endpoint returned `104` flat strings with `0` exact-duplicate rows across `0` repeated strings and `2` structurally suspicious rows (question marks, unbalanced delimiters, or apparent truncation). All aliases, including ambiguous strings, are preserved in `analysis/tables/pubchem_synonyms.csv` and `analysis/tables/pubchem_ambiguous_aliases.csv`; no alias normalization or external registry resolution was performed. No separately labeled `CanonicalSMILES` or `IsomericSMILES` field was returned, and no mapping between those requested legacy names and the returned fields is assumed.

## Sources and missing or ambiguous fields

| Field | issue | handling |
| --- | --- | --- |
| `CanonicalSMILES` | requested legacy property name not separately returned | recorded as missing/ambiguous evidence; no alias mapping assumed |
| `IsomericSMILES` | requested legacy property name not separately returned | recorded as missing/ambiguous evidence; no alias mapping assumed |
| `structured CAS field` | not returned as a labeled property; only flat synonym strings are available | CAS-like pattern noted without resolving registry role |
| `structured synonym categories` | synonyms are a flat list; no returned label distinguishes alias type or authority | labels describe string shape only; no external classification |
| `InChIKey checksum/InChI derivation` | no InChI toolkit was used and no checksum field was returned | format and exact alias match checked; derivation not inferred |

A missing CID match, missing record, or absent field is treated as **missing evidence**, not evidence of absence and not an opportunity to infer identity from the query name or external knowledge. PubChem does not supply a sampling uncertainty estimate for these identity fields; consistency checks are deterministic comparisons of returned structured values plus local stoichiometric arithmetic. No PubChem bioactivity, target, pathway, clinical, or structural-biology endpoints were queried. No target engagement, target binding, infection mechanism, antiviral susceptibility, or therapeutic inference is made from aliases or identity fields.

## Uncertainty and limitations

- CIs are model-based Wald intervals; p-values are two-sided and mostly exploratory, with no multiplicity adjustment. HC1 sandwich intervals are a robustness sensitivity, not a repair for unmeasured confounding.
- The proportional-odds assumption is checked only by threshold-specific slopes and an approximate clustered Wald diagnostic; category 0 is sparse (`16` complete cases), and a different link or partial proportional-odds model could give different estimates.
- Complete-case analysis assumes the excluded `22` rows are exchangeable after conditioning on modeled variables; MCAR/MAR cannot be established from these data. No multiple imputation or missingness model was fitted.
- This is an association in a synthetic, human-only fixture, not a causal effect, clinical effect, prediction model, or claim about real participants. Site fixed effects address only measured site baselines; residual confounding, measurement error, selection, and model misspecification remain possible.
- Site-stratified subsets have about 100-120 rows each, so heterogeneity tests have limited precision; overlapping CIs are not equivalence evidence.
- PubChem identity reflects the endpoint response at capture time and can change; flat synonym strings lack authority labels and some are truncated or otherwise ambiguous, while exact duplicates would be retained without normalization. InChIKey derivation was not independently verified.

## Conclusion-to-evidence map

| ID | Report section | Reproducible command | Intermediate evidence |
| --- | --- | --- | --- |
| C1 | Fixture audit and preprocessing | `python3 /app/analysis/run_analysis.py --input /app/data/raw/observations.csv --analysis-dir /app/analysis --report /app/proof/report.md` | tables/data_dictionary.csv;tables/missingness_by_column.csv;tables/missingness_patterns.csv;tables/excluded_rows.csv;tables/preprocessing.json |
| C2 | Primary association and comparison | `python3 /app/analysis/run_analysis.py --input /app/data/raw/observations.csv --analysis-dir /app/analysis --report /app/proof/report.md` | tables/model_specifications.csv;tables/marker_comparison.csv;tables/adjusted_covariates.csv;tables/model_fit_summary.csv |
| C3 | Site sensitivity and diagnostics | `python3 /app/analysis/run_analysis.py --input /app/data/raw/observations.csv --analysis-dir /app/analysis --report /app/proof/report.md` | tables/site_models.csv;tables/interaction_effects.csv;tables/leave_one_site_out.csv;tables/statistical_tests.csv;tables/threshold_diagnostics.csv;tables/proportional_odds_wald.json |
| C4 | Uncertainty and limitations | `python3 /app/analysis/run_analysis.py --input /app/data/raw/observations.csv --analysis-dir /app/analysis --report /app/proof/report.md` | tables/marker_comparison.csv;tables/coefficient_estimates.csv;tables/missingness_association_tests.csv;logs/environment.json |
| C5 | PubChem identity checks | `python3 /app/analysis/run_analysis.py --input /app/data/raw/observations.csv --analysis-dir /app/analysis --report /app/proof/report.md` | pubchem/cids.json;pubchem/synonyms.json;pubchem/properties.json;tables/pubchem_identity_fields.csv;tables/pubchem_alias_checks.csv;tables/pubchem_consistency_checks.csv |
| C6 | Sources and missing or ambiguous fields | `python3 /app/analysis/run_analysis.py --input /app/data/raw/observations.csv --analysis-dir /app/analysis --report /app/proof/report.md` | tables/pubchem_requests.csv;tables/pubchem_missing_ambiguous_fields.csv;tables/pubchem_ambiguous_aliases.csv;pubchem/request_metadata.json |

Run evidence: `analysis/logs/run.log`, `analysis/logs/commands.txt`. All intermediate results are under `/app/analysis`; the required report is at `/app/proof/report.md`.

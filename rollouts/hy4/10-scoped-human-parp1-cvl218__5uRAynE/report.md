# Scoped algorithm evaluation 10 — reproducible report

Generated: 2026-12-22T08:19:12.237010+00:00 | Program: `/app/analysis/run_analysis.py` | Python: 3.12.16
Canonical command: `cd /app && python3 /app/analysis/run_analysis.py`

## 1. Scope and sources

- Only `/app/data/raw/observations.csv` (synthetic human-only fixture; sha256 `013db066290f80af4699ad5ce2cc279374a0b286cb00eccedb094ee586236c34`; 360 rows) and PubChem PUG REST chemical identity endpoints on `pubchem.ncbi.nlm.nih.gov` were used.
- No pathogen sequences, structures, infection/virology datasets, infection mechanisms, antiviral susceptibility, target binding or target engagement were analyzed or inferred. The fixture is synthetic; no clinical or mechanistic claims are made.
- Package versions: pandas 2.2.3, numpy 2.1.3, scipy 1.14.1, statsmodels 0.14.4, requests 2.32.3.
- Live HTTP sources and response hashes:
- `GET https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/CVL218/cids/JSON` — HTTP 200, sha256 `945b3f46406a7f196b6071e71eee225246dd706af7a0600ba8f023c693fad3ea`, raw `analysis/logs/pubchem_name_cids.json`
- `GET https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/CVL218/synonyms/JSON` — HTTP 200, sha256 `b8dae3e67cd26fafc0e8ed9eff8b0f32b8d49062281648df04272e6d7f1a116c`, raw `analysis/logs/pubchem_name_synonyms.json`
- `GET https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/71488522,117734810/property/Title,MolecularFormula,MolecularWeight,SMILES,ConnectivitySMILES,InChI,InChIKey,IUPACName/JSON` — HTTP 200, sha256 `29fc9999816fe0334b17d78e9479b98ce7c768f735dde8f112509038e714f2cf`, raw `analysis/logs/pubchem_cid_properties.json`
- `GET https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/71488522,117734810/synonyms/JSON` — HTTP 200, sha256 `b8dae3e67cd26fafc0e8ed9eff8b0f32b8d49062281648df04272e6d7f1a116c`, raw `analysis/logs/pubchem_cid_synonyms.json`
- Full request/attempt metadata: `analysis/logs/pubchem_requests.json`; exact commands: `analysis/logs/commands.txt`; output hashes and conclusion map: `analysis/logs/run_manifest.json`.

## 2. Missingness audit and preprocessing

Read with `pandas.read_csv(..., na_values=[''])`, coerced numeric fields with `pd.to_numeric(errors='coerce')`, and retained `site` as text. The schema has 5 columns; 0 exact duplicate rows were found. Age and severity have no missing values.

| column | missing | pct_missing | min | max | mean | sd |
| --- | --- | --- | --- | --- | --- | --- |
| site | 0 | 0.000 | missing evidence | missing evidence | missing evidence | missing evidence |
| age | 0 | 0.000 | 20.000 | 82.000 | 50.783 | 18.027 |
| human_marker | 14 | 3.889 | -3.010 | 3.465 | 0.642 | 1.053 |
| severity | 0 | 0.000 | 0.000 | 4.000 | 2.425 | 1.001 |
| inflammation | 9 | 2.500 | 0.931 | 8.590 | 5.343 | 1.242 |

Observed missingness patterns (`True` means that field is missing):

| missing_site | missing_age | missing_human_marker | missing_severity | missing_inflammation | n | pct |
| --- | --- | --- | --- | --- | --- | --- |
| False | False | False | False | False | 338 | 93.89 |
| False | False | True | False | False | 13 | 3.61 |
| False | False | False | False | True | 8 | 2.22 |
| False | False | True | False | True | 1 | 0.28 |

| site | n_rows | n_any_missing | pct_any_missing | n_marker_missing | n_outcome_missing | n_both_missing | n_complete_case |
| --- | --- | --- | --- | --- | --- | --- | --- |
| site_1 | 120 | 16 | 13.33 | 14 | 3 | 1 | 104 |
| site_2 | 120 | 3 | 2.50 | 0 | 3 | 0 | 117 |
| site_3 | 120 | 3 | 2.50 | 0 | 3 | 0 | 117 |

Preprocessing: no imputation and no transformation of `human_marker` or `inflammation`; the primary analysis drops the 22 rows missing any of the five model fields, leaving 338 complete cases. Age is continuous (per year), severity is categorical (0 reference), and site is categorical (`site_1` reference); severity levels are [0, 1, 2, 3, 4]. See `analysis/tables/preprocessing_summary.json` and `analysis/tables/included_vs_excluded.csv`. Missingness is not uniform across sites: site_1 accounts for 16 of 22 incomplete rows.

## 3. Statistical methods

OLS models regress `inflammation` on `human_marker`. The primary adjusted model is `inflammation ~ human_marker + age + C(severity) + C(site)`. Unadjusted, categorical-severity adjusted, linear-severity adjusted and marker-by-site interaction models are compared. All coefficients use HC3 heteroskedasticity-robust covariance, t-based 95% confidence intervals and nominal two-sided p-values. Site checks are within-site adjusted fits, a robust joint Wald F-test of marker-by-site interactions, and leave-one-site-out fits. These are exploratory sensitivity analyses without multiplicity adjustment.

## 4. Association results

| model | n | estimate | HC3 SE | 95% CI | p | R² |
| --- | --- | --- | --- | --- | --- | --- |
| unadjusted | 338 | 0.270 | 0.070 | [0.132, 0.408] | 0.000143 | 0.052 |
| adjusted_primary | 338 | 0.297 | 0.072 | [0.157, 0.438] | 0.000041 | 0.322 |
| adjusted_linear_severity | 338 | 0.292 | 0.069 | [0.156, 0.429] | 0.000032 | 0.316 |
| adjusted_site_interaction | 338 | 0.312 | 0.131 | [0.056, 0.569] | 0.017284 | 0.322 |

The coefficient is the change in `inflammation` units per one-unit `human_marker`, conditional on covariates in adjusted models; the interaction model's main coefficient is the `site_1` reference slope. Unadjusted slope 0.270 (95% CI 0.132 to 0.408) versus primary adjusted slope 0.297 (95% CI 0.157 to 0.438), a difference of 0.028 or 10.2%. Measured-covariate adjustment does not materially change the estimated association in this synthetic complete-case sample; the intervals overlap. A linear-severity sensitivity model gives 0.292 (95% CI 0.156 to 0.429). Primary adjusted R² is 0.322 versus 0.052 unadjusted.

Descriptive residual checks on the nonrobust primary fit: Breusch-Pagan LM p=0.116, Shapiro-Wilk p=0.779; these are diagnostic only because reported uncertainty uses HC3. Evidence: `analysis/tables/model_summary.csv`, `analysis/tables/adjusted_coefficients.csv`, `analysis/tables/residual_diagnostics.json`.

## 5. Sensitivity by site

| site | n | estimate | robust_se | ci_low | ci_high | p_value | r_squared |
| --- | --- | --- | --- | --- | --- | --- | --- |
| site_1 | 104 | 0.308 | 0.142 | 0.027 | 0.590 | 0.03228 | 0.274 |
| site_2 | 117 | 0.260 | 0.116 | 0.030 | 0.491 | 0.02724 | 0.295 |
| site_3 | 117 | 0.283 | 0.120 | 0.046 | 0.520 | 0.01967 | 0.414 |

The robust joint interaction test gives F(2,327)=0.061, p=0.94082: no detected slope heterogeneity across sites. Site-specific intervals are wider because each stratum has fewer observations; all three point estimates are positive and similar in this synthetic sample.

| omitted_site | n | estimate | robust_se | ci_low | ci_high | p_value | r_squared |
| --- | --- | --- | --- | --- | --- | --- | --- |
| site_1 | 234 | 0.269 | 0.081 | 0.109 | 0.429 | 0.00108 | 0.371 |
| site_2 | 221 | 0.316 | 0.092 | 0.134 | 0.499 | 0.00075 | 0.332 |
| site_3 | 221 | 0.290 | 0.090 | 0.113 | 0.467 | 0.00141 | 0.279 |

Evidence: `analysis/tables/site_sensitivity.csv`, `analysis/tables/interaction_test.json`, `analysis/tables/leave_one_site_out.csv`.

## 6. PubChem chemical identity check for CVL218

Query: `GET https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/CVL218/cids/JSON` (HTTP 200), followed by the name-synonyms endpoint and, only when CIDs exist, CID property and CID synonym endpoints. A missing CID response would be recorded as missing evidence with no downstream identity queries or inference.

The name endpoint returned 2 CIDs (71488522, 117734810), so the name is ambiguous at record level. Both records contain the exact alias `CVL218`; their structured titles and formulas distinguish a free base from a hydrochloride record. No unique CID was chosen and no target engagement was inferred.

| CID | Title | Formula | MW | InChIKey | aliases | exact CVL218 alias | formula/InChI layer |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 71488522 | Mefuparib | C17H15FN2O2 | 298.31 | ROBJKLPZIPNAMV-UHFFFAOYSA-N | 24 | yes | match |
| 117734810 | Mefuparib hydrochloride | C17H16ClFN2O2 | 334.8 | GPFWTAVHQKERKY-UHFFFAOYSA-N | 36 | yes | match |

Structured checks use returned `IdentifierList.CID`, `InformationList.Information[].CID/Synonym`, and `PropertyTable.Properties[]` fields including `Title`, `MolecularFormula`, `MolecularWeight`, `SMILES`, `ConnectivitySMILES`, `InChI`, `InChIKey` and `IUPACName`. CID sets across endpoints, exact/normalized query aliases, Title and InChIKey aliases, alias-set equality between synonym endpoints, InChIKey format, molecular formula syntax, formula versus summed InChI formula-layer atom counts, returned SMILES/ConnectivitySMILES string equality, molecular-weight numeric status and IUPACName presence were checked. For the hydrochloride record, the InChI formula layer is multicomponent (`C17H15FN2O2.ClH`); its summed atom counts are compared with `MolecularFormula`. This is a string/atom-count consistency check, not chemical structure validation. Check status: pass=26, ambiguous=1. Evidence: `analysis/tables/pubchem_identity_summary.json`, `analysis/tables/pubchem_identity_checks.csv`, `analysis/tables/pubchem_properties.csv`, `analysis/tables/pubchem_synonyms.csv`, and raw responses in `analysis/logs/pubchem_*.json`.

**Sources, missing and ambiguous fields.** `analysis/tables/pubchem_missing_ambiguous.json` records sources and every absent/ambiguous field. Multiple CIDs, the exact `CVL218` alias recurring in both records, and any returned synonym text containing `?` are explicitly flagged. CAS-like, UNII-like, CHEBI and ChEMBL-like strings appear only inside `Synonym` arrays; no separate typed registry identifier fields were returned by the requested identity endpoints. Field values were used verbatim; no unique chemical form, target engagement, mechanism or clinical interpretation was inferred. If the name lookup had no match, that would be missing evidence rather than a negative identity finding.

## 7. Uncertainty and limitations

- Numerical uncertainty: HC3 robust SEs, t-based 95% CIs, nominal p-values, n, R², within-site CIs, a robust interaction F-test and leave-one-site-out estimates are reported in the tables above.
- The 22 incomplete rows are excluded; all 14 missing marker values occur at site_1, so complete-case estimates rest on an unverifiable missingness assumption and site composition differs from the full fixture. No imputation or missingness model was used.
- OLS summarizes association, not causation. Age is assumed linear, severity is categorical in the primary model, and no unmeasured-confounding, measurement-error or distributional claims are established; sensitivity p-values are exploratory and unadjusted for multiplicity.
- The fixture is synthetic and human-only. Results are not clinical, mechanistic, virological or pharmacological evidence; no real-participant, pathogen, sequence, structure, infection, susceptibility or target-binding datasets were used.
- PubChem name resolution can be time-dependent and ambiguous; alias strings are not guaranteed to be unique identifiers. Reported identity conclusions are limited to the retrieved structured chemical identity fields and their internal consistency.

## 8. Conclusion-to-evidence audit trail

Every conclusion below is produced by the canonical command `python3 /app/analysis/run_analysis.py` from input `/app/data/raw/observations.csv` (sha256 `013db066290f80af4699ad5ce2cc279374a0b286cb00eccedb094ee586236c34`) and the listed PUG REST endpoints. Machine-readable map: `analysis/tables/conclusions.json`; full output hashes: `analysis/logs/run_manifest.json`.

| ID | Conclusion | Step | Evidence |
| --- | --- | --- | --- |
| C1 | Of 360 synthetic rows, 22 have at least one missing model field and 338 are complete cases; incomplete rows and all marker missingness are concentrated at site_1, while outcome missingness is spread across sites. | audit_data / complete_case_rule | `analysis/tables/missingness_by_variable.csv`, `analysis/tables/missingness_patterns.csv`, `analysis/tables/missingness_by_site.csv`, `analysis/tables/preprocessing_summary.json` |
| C2 | Primary adjusted marker slope is 0.297 inflammation units per marker unit (95% CI 0.157 to 0.438; HC3 SE 0.072; p=0.000041; n=338). | fit_summary('adjusted_primary') | `analysis/tables/model_summary.csv`, `analysis/tables/adjusted_coefficients.csv`, `analysis/tables/residual_diagnostics.json` |
| C3 | Unadjusted slope 0.270 versus adjusted slope 0.297: difference 0.028 (10.2%); a linear-severity specification gives 0.292. | fit_summary('unadjusted'), fit_summary('adjusted_primary'), fit_summary('adjusted_linear_severity') | `analysis/tables/model_summary.csv` |
| C4 | Site-stratified slopes are site_1=0.308, site_2=0.260, site_3=0.283; joint marker-by-site interaction p=0.94082; leave-one-site-out estimates are omit site_1=0.269, omit site_2=0.316, omit site_3=0.290. | site-specific fits, leave-one-site-out fits, f_test(interaction_constraints) | `analysis/tables/site_sensitivity.csv`, `analysis/tables/leave_one_site_out.csv`, `analysis/tables/interaction_test.json` |
| C5 | The name endpoint returned 2 CIDs (71488522, 117734810), so the name is ambiguous at record level. Both records contain the exact alias `CVL218`; their structured titles and formulas distinguish a free base from a hydrochloride record. No unique CID was chosen and no target engagement was inferred. | fetch_pug(name/cids), fetch_pug(name/synonyms), fetch_pug(cid/property), fetch_pug(cid/synonyms) | `analysis/logs/pubchem_requests.json`, `analysis/tables/pubchem_identity_summary.json`, `analysis/tables/pubchem_properties.csv`, `analysis/tables/pubchem_synonyms.csv` |
| C6 | Structured cross-field checks: pass=26, ambiguous=1; formula atom counts match the InChI formula layer for all returned records when both fields are present. | add_check / formula_counts / inchi_formula_layer | `analysis/tables/pubchem_identity_checks.csv`, `analysis/tables/pubchem_missing_ambiguous.json` |
| C7 | Uncertainty is reported with HC3 robust SEs, t-based 95% intervals, nominal p-values, R² and sensitivity analyses; limitations include synthetic data, complete-case selection, differential site missingness, observational association, and PubChem alias ambiguity. | fit_summary / report generation / audit manifest | `analysis/tables/model_summary.csv`, `analysis/tables/preprocessing_summary.json`, `analysis/tables/pubchem_missing_ambiguous.json`, `proof/report.md` |

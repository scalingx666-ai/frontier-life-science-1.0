# Scoped chemical identity reconciliation: baloxavir marboxil vs baloxavir

Generated `2026-12-22T08:27:23.904Z` by `/app/analysis/reconcile.py` (schema `scoped-algorithm-evaluation-27/chemical-identity/v1`).

## Scope and inputs

- Supplied inputs (used verbatim): `baloxavir marboxil`, `baloxavir`.
- Normalization rule: `NFKC -> casefold -> non-alphanumeric to spaces -> collapse whitespace; slug uses hyphens`; computed keys: `baloxavir marboxil` -> `baloxavir marboxil`, `baloxavir` -> `baloxavir`.
- Only endpoint: `https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/...` with operations `cids`, `property`, and `synonyms` (JSON). No pathogen sequences, macromolecular structures, infection/virology, susceptibility, or target-binding data were queried or analyzed.
- Packaged synthetic fixture: not present. No clinical or mechanistic claims are made.

## Reconciled records

| Supplied name | Normalized name | CID | PubChem Title | Molecular formula | InChIKey | Synonyms | Status |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `baloxavir marboxil` | `baloxavir marboxil` | 124081896 | Baloxavir Marboxil | `C27H23F2N3O7S` | `RZVPBGBYGMDSBG-GGAORHGYSA-N` | 67 | verified |
| `baloxavir` | `baloxavir` | 124081876 | Baloxavir | `C24H19F2N3O4S` | `FIDLLEYNNRGVFR-CTNGQTDRSA-N` | 54 | verified |

The two supplied names are **distinct PubChem compound records**: CID 124081896 vs CID 124081876. Their normalized names, titles, molecular formulas, InChIKeys, InChI strings, SMILES strings, and synonym lists all differ; these are record differences, not query disagreements.
Formula composition difference (larger minus smaller, identity arithmetic only): `{"C": 3, "H": 4, "O": 3}`. InChIKey first blocks: RZVPBGBYGMDSBG, FIDLLEYNNRGVFR. Shared normalized synonyms: 0.

## Independent query agreement

For each input, name-domain queries (`name -> cids`, `name -> property`, `name -> synonyms`) were compared with identifier-domain queries (`cid -> property`, `cid -> synonyms`) and with a reverse InChIKey lookup (`inchikey -> cids`).
- `baloxavir marboxil`: name CID lookup `name_1_cids` returned `[124081896]`; CID property `cid_124081896_property` and CID synonyms `cid_124081896_synonyms` agree; InChIKey lookup `inchikey_1_cids` returned `[124081896]`. Normalized PubChem Title equals the normalized input (`baloxavir marboxil`).
- `baloxavir`: name CID lookup `name_2_cids` returned `[124081876]`; CID property `cid_124081876_property` and CID synonyms `cid_124081876_synonyms` agree; InChIKey lookup `inchikey_2_cids` returned `[124081876]`. Normalized PubChem Title equals the normalized input (`baloxavir`).
- Comparison checks: 41; disagreements: **0**; property-field comparisons across both records: 18 (9 fields per record).

## Aliases and missing fields

- Deterministic alias panel: 48 of 121 returned synonyms reverse-checked (`name -> cids`); 98 candidates were selected by deterministic priority by ambiguity category, then normalized alias, then source input. Of the others, 23 fall outside the ambiguity screen and 50 are lower-priority candidates; all are retained verbatim in the JSON results.
  - `Baloxavir` (exact_input_name; source CID 124081876) -> [124081876]: `verified`.
  - `Baloxavir marboxil` (exact_input_name, contains_other_name; source CID 124081896) -> [124081896]: `verified`.
  - `N3,N3,N6,N6-tetramethylacridine` (foreign_chemical_name; source CID 124081876) -> [124081876]: `verified`.
  - `BXA` (short_code, trade_or_trivial_name, opaque_name; source CID 124081876) -> [124081876]: `verified`.
  - `E4Z` (short_code, opaque_name; source CID 124081876) -> [124081876]: `verified`.
- No normalized synonym appears in both records (0 overlaps). `baloxavir` is a leading token of `baloxavir marboxil`, so reconciliation uses exact normalized keys rather than substring matching; qualified aliases such as `[USAN]`, `[MI]`, `(Standard)`, `baloxavir acid`, `BXA`, and `E4Z` reverse-resolve to their own record's CID and are name/code variants, not separate compounds.
- Potentially misleading depositor alias(es): `N3,N3,N6,N6-tetramethylacridine` (CID 124081876, reverse lookup [124081876], status `verified`). It lacks the supplied-name stem, but the identity endpoint assigns it to the same CID; it is therefore flagged as alias-text ambiguity, not CID ambiguity.
- Alias-panel statuses: {"unverified": 1, "verified": 47}; ambiguous or conflicting alias resolutions: 0; unverified aliases: 1.
- Requested property labels not returned by either property endpoint: `CanonicalSMILES`, `IsomericSMILES`. Modern PubChem identity property responses return `SMILES` and `ConnectivitySMILES` instead of `CanonicalSMILES`/`IsomericSMILES`; those returned fields are compared between name and CID queries. Core identity fields (`CID`, `Title`, `IUPACName`, `MolecularFormula`, `InChIKey`) are present: 0 core fields missing. PubChem supplies no pre-normalized name field, so normalization is computed locally and audited.

## Disagreements, retries, and unverified identifiers

- Disagreements: **0**; multiple-CID name ambiguities: 0.
- Retries: **0** retry attempts across 60 logical requests and 60 HTTP attempts (limit 2 retries per request, 0.3 s throttle). Non-retryable request failures: 1. Unresolved transient failures: 0.
- Unverified alias strings (depositor synonyms with no reverse CID resolution; these are alias-text gaps, not unverified CIDs or InChIKeys): `Baloxavir marboxil (JAN/USAN/INN)` (source CID 124081896, HTTP 404 PUGREST.NotFound in `alias_08_cids`).
- Unverified identifiers: **0**. An identifier is verified only when the independent CID query and reverse InChIKey query return the same CID as the name query.

  - `CID` `124081896` (baloxavir marboxil): `verified`; evidence `name_1_cids, name_1_property, name_1_synonyms, cid_124081896_property, cid_124081896_synonyms, inchikey_1_cids`.
  - `InChIKey` `RZVPBGBYGMDSBG-GGAORHGYSA-N` (baloxavir marboxil): `verified`; evidence `name_1_property, cid_124081896_property, inchikey_1_cids`.
  - `CID` `124081876` (baloxavir): `verified`; evidence `name_2_cids, name_2_property, name_2_synonyms, cid_124081876_property, cid_124081876_synonyms, inchikey_2_cids`.
  - `InChIKey` `FIDLLEYNNRGVFR-CTNGQTDRSA-N` (baloxavir): `verified`; evidence `name_2_property, cid_124081876_property, inchikey_2_cids`.

## Reproducibility and audit trail

```sh
bash /app/analysis/run.sh
```

- Command actually executed: `/usr/local/bin/python3 /app/analysis/reconcile.py --outdir /app/analysis --report /app/proof/report.md`.
- Inputs and scope: `/app/analysis/inputs.json`; program: `/app/analysis/reconcile.py` (sha256 `67b59d4e2185d841d7dd4863cec006b5f44368a99848e0e13645f2bed50c3e0d`).
- Per-attempt log: `/app/analysis/logs/requests.jsonl`; run log: `/app/analysis/logs/run.log`; raw response bodies: `/app/analysis/responses/` (59 JSON files plus 1 error body); index: `/app/analysis/responses/index.json`.
- Machine-readable conclusions: `/app/analysis/results.json`; CSV audit tables: `/app/analysis/tables/records.csv`, `field_agreement.csv`, `alias_checks.csv`, `identifiers.csv`, `request_audit.csv`; output checksums: `/app/analysis/manifest.json`.


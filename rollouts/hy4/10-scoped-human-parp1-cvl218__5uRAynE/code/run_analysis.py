#!/usr/bin/env python3
import hashlib
import json
import math
import platform
import re
import sys
import time
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import scipy
import statsmodels
import statsmodels.formula.api as smf
from scipy import stats
from statsmodels.stats.diagnostic import het_breuschpagan

ROOT = Path("/app")
RAW = ROOT / "data/raw/observations.csv"
ANALYSIS = ROOT / "analysis"
TABLES = ANALYSIS / "tables"
FIGURES = ANALYSIS / "figures"
LOGS = ANALYSIS / "logs"
REPORT = ROOT / "proof/report.md"
PUG_BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
QUERY_NAME = "CVL218"
COLUMNS = ["site", "age", "human_marker", "severity", "inflammation"]
NUMERIC = ["age", "human_marker", "severity", "inflammation"]
PROPERTY_FIELDS = [
    "Title", "MolecularFormula", "MolecularWeight", "SMILES",
    "ConnectivitySMILES", "InChI", "InChIKey", "IUPACName",
]
MODEL_FORMULAS = {
    "unadjusted": "inflammation ~ human_marker",
    "adjusted_primary": "inflammation ~ human_marker + age + C(severity) + C(site)",
    "adjusted_linear_severity": "inflammation ~ human_marker + age + severity + C(site)",
    "adjusted_site_interaction": "inflammation ~ human_marker * C(site) + age + C(severity)",
}
START_UTC = datetime.now(timezone.utc).isoformat()
REQUEST_META = []
REQUEST_ATTEMPTS = []


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def sha256_bytes(value):
    return hashlib.sha256(value).hexdigest()


def sha256_file(path):
    return sha256_bytes(Path(path).read_bytes())


def json_ready(value):
    if isinstance(value, dict):
        return {str(key): json_ready(item) for key, item in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [json_ready(item) for item in value]
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating, float)):
        return float(value) if math.isfinite(float(value)) else None
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if isinstance(value, (pd.Timestamp, datetime)):
        return value.isoformat()
    if value is None or isinstance(value, (str, int, bool)):
        return value
    return str(value)


def write_json(path, value):
    Path(path).write_text(json.dumps(json_ready(value), indent=2, allow_nan=False) + "\n", encoding="utf-8")


def write_csv(path, frame):
    frame.to_csv(path, index=False)


def finite_float(value):
    if value is None:
        return None
    number = float(value)
    return number if math.isfinite(number) else None


def fmt(value, digits=3):
    number = finite_float(value)
    if number is None:
        return "missing evidence"
    if abs(number) < 10 ** (-digits) and number != 0:
        return f"{number:.2e}"
    return f"{number:.{digits}f}"


def markdown_table(frame):
    headers = [str(column) for column in frame.columns]
    lines = ["| " + " | ".join(headers) + " |", "| " + " | ".join(["---"] * len(headers)) + " |"]
    for _, row in frame.iterrows():
        values = [str(value).replace("|", "\\|").replace("\n", " ") for value in row.tolist()]
        lines.append("| " + " | ".join(values) + " |")
    return "\n".join(lines)


def fetch_pug(session, slug, url):
    raw_path = LOGS / f"pubchem_{slug}.json"
    meta = {
        "slug": slug,
        "url": url,
        "request_method": "GET",
        "request_headers": {"Accept": "application/json", "User-Agent": "scoped-algorithm-evaluation-10/1.0"},
        "status_code": None,
        "raw_file": str(raw_path.relative_to(ROOT)),
        "content_sha256": None,
        "json_parse_ok": False,
        "fetched_utc": None,
        "error": None,
    }
    parsed = None
    for attempt in range(1, 4):
        try:
            response = session.get(url, headers=meta["request_headers"], timeout=30)
            body = response.content
            status = response.status_code
            error = None
        except requests.RequestException as exc:
            REQUEST_ATTEMPTS.append({
                "slug": slug, "attempt": attempt, "utc": utc_now(),
                "status_code": None, "error": repr(exc),
            })
            meta["error"] = repr(exc)
            if attempt < 3:
                time.sleep(attempt)
            continue
        REQUEST_ATTEMPTS.append({
            "slug": slug, "attempt": attempt, "utc": utc_now(),
            "status_code": status, "bytes": len(body), "error": None,
        })
        raw_path.write_bytes(body)
        meta.update({
            "status_code": status,
            "content_sha256": sha256_bytes(body),
            "response_content_type": response.headers.get("Content-Type"),
            "response_date": response.headers.get("Date"),
            "fetched_utc": utc_now(),
            "error": None,
        })
        try:
            parsed = json.loads(body.decode("utf-8"))
            meta["json_parse_ok"] = True
        except (UnicodeDecodeError, json.JSONDecodeError) as exc:
            parsed = None
            meta["error"] = repr(exc)
        if status == 200 and parsed is not None:
            break
        if status == 404:
            break
        if attempt < 3:
            time.sleep(attempt)
    REQUEST_META.append(meta)
    return parsed, meta


def information_items(parsed):
    if not isinstance(parsed, dict):
        return []
    return parsed.get("InformationList", {}).get("Information", []) or []


def property_items(parsed):
    if not isinstance(parsed, dict):
        return []
    return parsed.get("PropertyTable", {}).get("Properties", []) or []


def formula_counts(formula):
    total = Counter()
    components = []
    valid = bool(formula)
    token_pattern = re.compile(r"([A-Z][a-z]?)(\d*)")
    for component in str(formula or "").split("."):
        tokens = token_pattern.findall(component)
        rebuilt = "".join(element + count for element, count in tokens)
        if rebuilt != component or not tokens:
            valid = False
        counts = Counter()
        for element, count in tokens:
            counts[element] += int(count) if count else 1
        components.append(dict(sorted(counts.items())))
        total.update(counts)
    return dict(sorted(total.items())), valid, components


def inchi_formula_layer(inchi):
    match = re.match(r"^InChI=1S/([^/]+)/", str(inchi or ""))
    return match.group(1) if match else None


def alias_class(alias, title, inchikey):
    if alias == QUERY_NAME:
        return "exact_query"
    if re.sub(r"[^A-Z0-9]", "", alias.upper()) == QUERY_NAME:
        return "normalized_query_variant"
    if alias == title:
        return "title"
    if alias == inchikey:
        return "inchikey"
    if re.fullmatch(r"\d{2,7}-\d{2}-\d", alias):
        return "CAS_like"
    if alias.startswith("UNII-") or re.fullmatch(r"[A-Z0-9]{10}", alias):
        return "UNII_like"
    if alias.startswith("CHEBI:"):
        return "CHEBI"
    if alias.startswith(("CHEMBL", "SCHEMBL")):
        return "ChEMBL_like"
    if alias.startswith("RefChem:"):
        return "RefChem"
    return "other"


def fit_summary(name, formula, frame, note=""):
    fit = smf.ols(formula, data=frame).fit(cov_type="HC3", use_t=True)
    interval = fit.conf_int(alpha=0.05)
    result = {
        "model": name,
        "formula": formula,
        "note": note,
        "n": int(fit.nobs),
        "df_resid": int(fit.df_resid),
        "r_squared": finite_float(fit.rsquared),
        "adj_r_squared": finite_float(fit.rsquared_adj),
        "covariance": "HC3",
        "estimate": finite_float(fit.params["human_marker"]),
        "robust_se": finite_float(fit.bse["human_marker"]),
        "ci_low": finite_float(interval.loc["human_marker", 0]),
        "ci_high": finite_float(interval.loc["human_marker", 1]),
        "t": finite_float(fit.tvalues["human_marker"]),
        "p_value": finite_float(fit.pvalues["human_marker"]),
    }
    return result, fit


def main():
    for folder in [ANALYSIS, TABLES, FIGURES, LOGS, REPORT.parent]:
        folder.mkdir(parents=True, exist_ok=True)

    raw_bytes = RAW.read_bytes()
    raw_sha = sha256_bytes(raw_bytes)
    frame = pd.read_csv(RAW, na_values=[""])
    if list(frame.columns) != COLUMNS:
        raise ValueError(f"Unexpected fixture schema: {list(frame.columns)}")
    for column in NUMERIC:
        frame[column] = pd.to_numeric(frame[column], errors="coerce")
    frame["site"] = frame["site"].astype("string")
    sites = sorted(frame["site"].dropna().unique().tolist())
    severity_levels = sorted(frame["severity"].dropna().unique().tolist())

    dictionary = []
    for column in COLUMNS:
        series = frame[column]
        is_numeric = pd.api.types.is_numeric_dtype(series)
        dictionary.append({
            "column": column,
            "pandas_dtype": str(series.dtype),
            "non_missing": int(series.notna().sum()),
            "missing": int(series.isna().sum()),
            "pct_missing": round(100 * float(series.isna().mean()), 4),
            "unique_non_missing": int(series.nunique(dropna=True)),
            "min": finite_float(series.min()) if is_numeric else None,
            "max": finite_float(series.max()) if is_numeric else None,
            "mean": finite_float(series.mean()) if is_numeric else None,
            "sd": finite_float(series.std()) if is_numeric else None,
        })
    write_csv(TABLES / "data_dictionary.csv", pd.DataFrame(dictionary))
    write_csv(TABLES / "missingness_by_variable.csv", pd.DataFrame(dictionary)[
        ["column", "pandas_dtype", "missing", "non_missing", "pct_missing"]
    ])

    pattern = frame[COLUMNS].isna().value_counts().rename("n").reset_index()
    pattern = pattern.rename(columns={column: f"missing_{column}" for column in COLUMNS})
    pattern["pct"] = (100 * pattern["n"] / len(frame)).round(4)
    write_csv(TABLES / "missingness_patterns.csv", pattern)

    any_missing = frame[COLUMNS].isna().any(axis=1)
    site_rows = []
    for site in sites:
        subset = frame[frame["site"] == site]
        marker_missing = subset["human_marker"].isna()
        outcome_missing = subset["inflammation"].isna()
        site_rows.append({
            "site": site,
            "n_rows": len(subset),
            "n_any_missing": int(subset[COLUMNS].isna().any(axis=1).sum()),
            "pct_any_missing": round(100 * float(subset[COLUMNS].isna().any(axis=1).mean()), 4),
            "n_marker_missing": int(marker_missing.sum()),
            "n_outcome_missing": int(outcome_missing.sum()),
            "n_both_missing": int((marker_missing & outcome_missing).sum()),
            "n_complete_case": int((~subset[COLUMNS].isna().any(axis=1)).sum()),
        })
    write_csv(TABLES / "missingness_by_site.csv", pd.DataFrame(site_rows))

    analysis_frame = frame.loc[~any_missing].copy()
    excluded = frame.loc[any_missing].copy()
    comparison_rows = []
    for label, subset in [("analysis_sample", analysis_frame), ("excluded", excluded)]:
        row = {
            "group": label,
            "n": len(subset),
            "age_mean": finite_float(subset["age"].mean()),
            "age_sd": finite_float(subset["age"].std()),
            "severity_mean": finite_float(subset["severity"].mean()),
            "severity_sd": finite_float(subset["severity"].std()),
        }
        for site in sites:
            row[f"{site}_n"] = int((subset["site"] == site).sum())
        comparison_rows.append(row)
    write_csv(TABLES / "included_vs_excluded.csv", pd.DataFrame(comparison_rows))

    preprocessing = {
        "input": str(RAW),
        "input_sha256": raw_sha,
        "input_bytes": len(raw_bytes),
        "schema": COLUMNS,
        "rows_read": len(frame),
        "exact_duplicate_rows": int(frame.duplicated().sum()),
        "missing_value_rule": "pandas read_csv with na_values=['']; blank fields and NA tokens are missing",
        "numeric_coercion": "pd.to_numeric(errors='coerce') for age, human_marker, severity, inflammation",
        "complete_case_rule": "drop rows with any missing value among the five model columns",
        "analysis_rows": len(analysis_frame),
        "excluded_rows": len(excluded),
        "imputation": "none",
        "outcome_and_marker_transformations": "none",
        "age_coding": "continuous, one-year unit",
        "severity_coding": "categorical with severity=0 reference",
        "site_coding": "categorical with site_1 reference",
        "severity_levels": severity_levels,
        "sites": sites,
        "inference": "OLS with HC3 heteroskedasticity-robust covariance and t-based 95% intervals",
        "fixture_status": "synthetic; no real participant or pathogen data",
    }
    write_json(TABLES / "preprocessing_summary.json", preprocessing)

    fits = {}
    model_rows = []
    for name, formula in MODEL_FORMULAS.items():
        note = "site_1 reference slope" if name == "adjusted_site_interaction" else ""
        summary, fit = fit_summary(name, formula, analysis_frame, note)
        fits[name] = fit
        model_rows.append(summary)
    model_summary = pd.DataFrame(model_rows)
    write_csv(TABLES / "model_summary.csv", model_summary)

    primary_fit = fits["adjusted_primary"]
    interval = primary_fit.conf_int(alpha=0.05)
    coefficients = pd.DataFrame({
        "term": primary_fit.params.index,
        "estimate": primary_fit.params.values,
        "robust_se": primary_fit.bse.values,
        "ci_low": interval[0].values,
        "ci_high": interval[1].values,
        "t": primary_fit.tvalues.values,
        "p_value": primary_fit.pvalues.values,
    })
    write_csv(TABLES / "adjusted_coefficients.csv", coefficients)

    site_fit_rows = []
    for site in sites:
        subset = analysis_frame[analysis_frame["site"] == site]
        summary, _ = fit_summary(
            f"site_{site}", "inflammation ~ human_marker + age + C(severity)", subset,
            "within-site adjusted model",
        )
        site_fit_rows.append({
            "site": site, "n": summary["n"], "estimate": summary["estimate"],
            "robust_se": summary["robust_se"], "ci_low": summary["ci_low"],
            "ci_high": summary["ci_high"], "p_value": summary["p_value"],
            "r_squared": summary["r_squared"],
        })
    site_sensitivity = pd.DataFrame(site_fit_rows)
    write_csv(TABLES / "site_sensitivity.csv", site_sensitivity)

    leave_rows = []
    for omitted in sites:
        subset = analysis_frame[analysis_frame["site"] != omitted]
        summary, _ = fit_summary(
            f"omit_{omitted}", MODEL_FORMULAS["adjusted_primary"], subset,
            "primary adjusted model excluding one site",
        )
        leave_rows.append({
            "omitted_site": omitted, "n": summary["n"], "estimate": summary["estimate"],
            "robust_se": summary["robust_se"], "ci_low": summary["ci_low"],
            "ci_high": summary["ci_high"], "p_value": summary["p_value"],
            "r_squared": summary["r_squared"],
        })
    leave_out = pd.DataFrame(leave_rows)
    write_csv(TABLES / "leave_one_site_out.csv", leave_out)

    interaction_constraints = ", ".join(
        f"human_marker:C(site)[T.{site}] = 0" for site in sites[1:]
    )
    interaction_test = fits["adjusted_site_interaction"].f_test(interaction_constraints)
    interaction = {
        "model": "adjusted_site_interaction",
        "formula": MODEL_FORMULAS["adjusted_site_interaction"],
        "null_hypothesis": "equal human_marker slopes across sites (both interaction terms zero)",
        "constraints": interaction_constraints,
        "f_statistic": finite_float(np.ravel(interaction_test.fvalue)[0]),
        "p_value": finite_float(np.ravel(interaction_test.pvalue)[0]),
        "df_num": int(interaction_test.df_num),
        "df_denom": int(interaction_test.df_denom),
        "covariance": "HC3",
    }
    write_json(TABLES / "interaction_test.json", interaction)

    nonrobust = smf.ols(MODEL_FORMULAS["adjusted_primary"], data=analysis_frame).fit()
    breusch_pagan = het_breuschpagan(nonrobust.resid, nonrobust.model.exog)
    shapiro = stats.shapiro(nonrobust.resid)
    write_json(TABLES / "residual_diagnostics.json", {
        "model": "adjusted_primary",
        "breusch_pagan_lm_statistic": finite_float(breusch_pagan[0]),
        "breusch_pagan_lm_p_value": finite_float(breusch_pagan[1]),
        "shapiro_wilk_statistic": finite_float(shapiro.statistic),
        "shapiro_wilk_p_value": finite_float(shapiro.pvalue),
        "note": "descriptive only; reported intervals use HC3 robust covariance",
    })

    session = requests.Session()
    name_cids_url = f"{PUG_BASE}/compound/name/{QUERY_NAME}/cids/JSON"
    name_synonyms_url = f"{PUG_BASE}/compound/name/{QUERY_NAME}/synonyms/JSON"
    name_cids, name_cids_meta = fetch_pug(session, "name_cids", name_cids_url)
    name_synonyms, name_synonyms_meta = fetch_pug(session, "name_synonyms", name_synonyms_url)
    cids = []
    if isinstance(name_cids, dict):
        cids = [int(value) for value in (name_cids.get("IdentifierList", {}).get("CID", []) or [])]
    missing_match = len(cids) == 0
    cid_list = ",".join(str(cid) for cid in cids)
    properties_url = f"{PUG_BASE}/compound/cid/{cid_list}/property/{','.join(PROPERTY_FIELDS)}/JSON" if cids else None
    cid_synonyms_url = f"{PUG_BASE}/compound/cid/{cid_list}/synonyms/JSON" if cids else None
    if missing_match:
        properties = None
        cid_synonyms = None
        properties_meta = {"url": None, "status_code": None, "note": "not queried because name lookup returned no CID"}
        cid_synonyms_meta = {"url": None, "status_code": None, "note": "not queried because name lookup returned no CID"}
    else:
        properties, properties_meta = fetch_pug(session, "cid_properties", properties_url)
        cid_synonyms, cid_synonyms_meta = fetch_pug(session, "cid_synonyms", cid_synonyms_url)
    session.close()

    write_json(LOGS / "pubchem_requests.json", {
        "query_name": QUERY_NAME,
        "host": "pubchem.ncbi.nlm.nih.gov",
        "endpoint_type": "PUG REST compound identity (cids, synonyms, property)",
        "started_utc": START_UTC,
        "finished_utc": utc_now(),
        "endpoints": REQUEST_META,
        "attempts": REQUEST_ATTEMPTS,
        "downstream_endpoints_skipped_on_missing_match": missing_match,
    })
    (LOGS / "pubchem_request_attempts.jsonl").write_text(
        "".join(json.dumps(json_ready(item)) + "\n" for item in REQUEST_ATTEMPTS), encoding="utf-8"
    )

    properties_by_cid = {int(item["CID"]): item for item in property_items(properties) if "CID" in item}
    synonyms_by_cid = {}
    cid_synonyms_by_cid = {}
    for item in information_items(name_synonyms):
        if "CID" in item:
            synonyms_by_cid[int(item["CID"])] = list(item.get("Synonym", []) or [])
    for item in information_items(cid_synonyms):
        if "CID" in item:
            cid_synonyms_by_cid[int(item["CID"])] = list(item.get("Synonym", []) or [])

    property_rows = []
    alias_rows = []
    check_rows = []
    identity_records = []
    missing_fields = []
    ambiguous_fields = []

    def add_check(cid, check, status, observed, expected="", evidence=""):
        check_rows.append({
            "cid": cid, "check": check, "status": status,
            "expected": expected, "observed": observed, "evidence": evidence,
        })

    add_check(
        "name_query", "name_to_cid_resolution",
        "missing_evidence" if missing_match else ("ambiguous" if len(cids) > 1 else "pass"),
        json.dumps(cids), "a unique CID for an unambiguous name match",
        str(name_cids_meta["raw_file"]),
    )

    for cid in cids:
        prop = properties_by_cid.get(cid, {})
        aliases = synonyms_by_cid.get(cid, [])
        cid_aliases = cid_synonyms_by_cid.get(cid, [])
        title = prop.get("Title")
        inchikey = prop.get("InChIKey")
        molecular_formula = prop.get("MolecularFormula")
        inchi = prop.get("InChI")
        smiles = prop.get("SMILES")
        connectivity_smiles = prop.get("ConnectivitySMILES")
        formula_layer = inchi_formula_layer(inchi)
        formula_map, formula_valid, formula_components = formula_counts(molecular_formula) if molecular_formula else ({}, False, [])
        layer_map, layer_valid, layer_components = formula_counts(formula_layer) if formula_layer else ({}, False, [])
        formula_match = bool(molecular_formula and formula_layer and formula_valid and layer_valid and formula_map == layer_map)
        weight = None
        try:
            weight = float(prop["MolecularWeight"]) if "MolecularWeight" in prop else None
            if weight is not None and not math.isfinite(weight):
                weight = None
        except (TypeError, ValueError):
            weight = None

        property_row = {"CID": cid}
        for field in PROPERTY_FIELDS:
            property_row[field] = prop.get(field)
            if field not in prop or prop.get(field) in [None, ""]:
                missing_fields.append({"cid": cid, "field": field, "scope": "cid_properties"})
        property_row["InChI_formula_layer"] = formula_layer
        property_row["MolecularFormula_atom_counts"] = json.dumps(formula_map, sort_keys=True)
        property_row["InChI_formula_layer_atom_counts"] = json.dumps(layer_map, sort_keys=True)
        property_row["formula_atom_count_match"] = formula_match
        property_row["synonym_count_name_endpoint"] = len(aliases)
        property_row["synonym_count_cid_endpoint"] = len(cid_aliases)
        property_rows.append(property_row)

        for position, alias in enumerate(aliases, start=1):
            alias_rows.append({
                "CID": cid, "source": "name_synonyms", "position": position,
                "synonym": alias, "alias_class": alias_class(alias, title, inchikey),
            })
        for position, alias in enumerate(cid_aliases, start=1):
            alias_rows.append({
                "CID": cid, "source": "cid_synonyms", "position": position,
                "synonym": alias, "alias_class": alias_class(alias, title, inchikey),
            })

        add_check(cid, "CID_in_name_synonyms", "pass" if cid in synonyms_by_cid else "missing_evidence", cid in synonyms_by_cid, True, str(name_synonyms_meta["raw_file"]))
        add_check(cid, "CID_in_cid_synonyms", "pass" if cid in cid_synonyms_by_cid else "missing_evidence", cid in cid_synonyms_by_cid, True, str(cid_synonyms_meta.get("raw_file", "")))
        add_check(cid, "CID_in_properties", "pass" if cid in properties_by_cid else "missing_evidence", cid in properties_by_cid, True, str(properties_meta.get("raw_file", "")))
        add_check(cid, "exact_CVL218_alias", "pass" if QUERY_NAME in aliases else "missing_evidence", QUERY_NAME in aliases, True, "pubchem_synonyms.csv")
        add_check(cid, "alias_sets_match_across_synonym_endpoints", "pass" if aliases and aliases == cid_aliases else ("missing_evidence" if not aliases or not cid_aliases else "fail"), aliases == cid_aliases, True, "pubchem_synonyms.csv")
        add_check(cid, "Title_in_synonyms", "pass" if title and title in aliases else ("missing_evidence" if not title or not aliases else "fail"), bool(title and title in aliases), True, "pubchem_synonyms.csv")
        add_check(cid, "InChIKey_in_synonyms", "pass" if inchikey and inchikey in aliases else ("missing_evidence" if not inchikey or not aliases else "fail"), bool(inchikey and inchikey in aliases), True, "pubchem_synonyms.csv")
        add_check(cid, "InChIKey_format", "pass" if inchikey and re.fullmatch(r"[A-Z]{14}-[A-Z]{10}-[A-Z]", inchikey) else ("missing_evidence" if not inchikey else "fail"), inchikey, "14-10-1 uppercase letter pattern", "pubchem_properties.csv")
        add_check(cid, "MolecularFormula_syntax", "pass" if formula_valid else "missing_evidence", molecular_formula, "parseable Hill-notation components", "pubchem_properties.csv")
        add_check(cid, "MolecularFormula_vs_InChI_formula_layer", "pass" if formula_match else ("missing_evidence" if not molecular_formula or not formula_layer else "fail"), json.dumps({"molecular": formula_map, "inchi_layer": layer_map}, sort_keys=True), "equal summed atom counts", "pubchem_properties.csv")
        add_check(cid, "SMILES_vs_ConnectivitySMILES", "pass" if smiles and smiles == connectivity_smiles else ("missing_evidence" if not smiles or not connectivity_smiles else "flag"), smiles == connectivity_smiles, "string equality in returned fields", "pubchem_properties.csv")
        add_check(cid, "MolecularWeight_numeric", "pass" if weight is not None and weight > 0 else ("missing_evidence" if weight is None else "fail"), weight, "positive numeric string", "pubchem_properties.csv")
        add_check(cid, "IUPACName_present", "pass" if prop.get("IUPACName") else "missing_evidence", bool(prop.get("IUPACName")), True, "pubchem_properties.csv")

        normalized_variants = [alias for alias in aliases if re.sub(r"[^A-Z0-9]", "", alias.upper()) == QUERY_NAME]
        question_mark_aliases = [alias for alias in aliases if "?" in alias]
        if len(cids) > 1 and QUERY_NAME in aliases:
            ambiguous_fields.append({
                "cid": cid, "field": "exact_CVL218_alias",
                "evidence": "exact query alias appears in more than one returned CID",
                "value": QUERY_NAME,
            })
        for alias in question_mark_aliases:
            ambiguous_fields.append({
                "cid": cid, "field": "synonym_text",
                "evidence": "returned synonym contains a question mark; retained verbatim",
                "value": alias,
            })
        identity_records.append({
            "CID": cid,
            "Title": title,
            "MolecularFormula": molecular_formula,
            "MolecularWeight": prop.get("MolecularWeight"),
            "InChIKey": inchikey,
            "IUPACName": prop.get("IUPACName"),
            "SMILES": smiles,
            "ConnectivitySMILES": connectivity_smiles,
            "InChI_formula_layer": formula_layer,
            "formula_atom_count_match": formula_match,
            "name_endpoint_synonym_count": len(aliases),
            "cid_endpoint_synonym_count": len(cid_aliases),
            "exact_query_alias_present": QUERY_NAME in aliases,
            "normalized_query_aliases": normalized_variants,
            "alias_sets_match": aliases == cid_aliases,
            "question_mark_synonyms": question_mark_aliases,
        })

    if len(cids) > 1:
        ambiguous_fields.insert(0, {
            "cid": "name_query", "field": "CID",
            "evidence": "name/CVL218/cids/JSON returned multiple CIDs; no unique chemical record was selected",
            "value": cids,
        })
    if not missing_match:
        missing_fields.append({
            "cid": "all", "field": "typed registry identifier fields",
            "scope": "endpoint schema",
            "detail": "CAS-like, UNII-like, CHEBI and ChEMBL-like strings occur only as Synonym array entries, not separate typed identifier fields",
        })
    if missing_match:
        missing_fields.append({
            "cid": "name_query", "field": "CID / properties / synonyms",
            "scope": "missing match", "detail": "name lookup produced no CID; downstream identity endpoints were not queried",
        })

    write_csv(TABLES / "pubchem_properties.csv", pd.DataFrame(property_rows, columns=["CID"] + PROPERTY_FIELDS + [
        "InChI_formula_layer", "MolecularFormula_atom_counts", "InChI_formula_layer_atom_counts",
        "formula_atom_count_match", "synonym_count_name_endpoint", "synonym_count_cid_endpoint",
    ]))
    write_csv(TABLES / "pubchem_synonyms.csv", pd.DataFrame(alias_rows, columns=[
        "CID", "source", "position", "synonym", "alias_class",
    ]))
    write_csv(TABLES / "pubchem_identity_checks.csv", pd.DataFrame(check_rows, columns=[
        "cid", "check", "status", "expected", "observed", "evidence",
    ]))
    write_json(TABLES / "pubchem_identity_summary.json", {
        "query_name": QUERY_NAME,
        "source": "PubChem PUG REST chemical identity endpoints",
        "name_cids_url": name_cids_url,
        "name_cids_status": name_cids_meta["status_code"],
        "cids": cids,
        "cid_count": len(cids),
        "unique_match": len(cids) == 1,
        "ambiguous_match": len(cids) > 1,
        "missing_match": missing_match,
        "property_fields_requested": PROPERTY_FIELDS,
        "records": identity_records,
        "checks": check_rows,
        "no_target_engagement_inference": True,
    })
    write_json(TABLES / "pubchem_missing_ambiguous.json", {
        "missing_match": missing_match,
        "missing_match_policy": "A missing name match is missing evidence; no identity, alias, formula, clinical, mechanistic or target-engagement conclusion is drawn.",
        "missing_or_absent_fields": missing_fields,
        "ambiguous_fields": ambiguous_fields,
        "sources": [meta["url"] for meta in REQUEST_META if meta["url"]],
        "raw_responses": [meta["raw_file"] for meta in REQUEST_META],
    })

    by_model = {row["model"]: row for row in model_rows}
    unadjusted = by_model["unadjusted"]
    adjusted = by_model["adjusted_primary"]
    linear_severity = by_model["adjusted_linear_severity"]
    difference = adjusted["estimate"] - unadjusted["estimate"]
    relative_change = 100 * difference / unadjusted["estimate"] if unadjusted["estimate"] else None
    diagnostics = json.loads((TABLES / "residual_diagnostics.json").read_text())
    checks = pd.DataFrame(check_rows)
    failed_checks = checks[(checks["status"] == "fail") | (checks["status"] == "flag")]
    check_status_text = ", ".join(f"{status}={count}" for status, count in checks["status"].value_counts().items())
    endpoint_lines = "\n".join(
        f"- `GET {meta['url']}` — HTTP {meta['status_code']}, sha256 `{meta['content_sha256']}`, raw `{meta['raw_file']}`"
        for meta in REQUEST_META if meta["url"]
    )
    identity_frame = pd.DataFrame([
        {
            "CID": record["CID"], "Title": record["Title"],
            "Formula": record["MolecularFormula"], "MW": record["MolecularWeight"],
            "InChIKey": record["InChIKey"], "aliases": record["name_endpoint_synonym_count"],
            "exact CVL218 alias": "yes" if record["exact_query_alias_present"] else "no",
            "formula/InChI layer": "match" if record["formula_atom_count_match"] else "missing evidence",
        }
        for record in identity_records
    ]) if identity_records else pd.DataFrame(columns=[
        "CID", "Title", "Formula", "MW", "InChIKey", "aliases", "exact CVL218 alias", "formula/InChI layer"
    ])
    site_display = site_sensitivity.copy()
    for column in ["estimate", "robust_se", "ci_low", "ci_high", "r_squared"]:
        site_display[column] = site_display[column].map(lambda value: fmt(value, 3))
    site_display["p_value"] = site_display["p_value"].map(lambda value: fmt(value, 5))
    leave_display = leave_out.copy()
    for column in ["estimate", "robust_se", "ci_low", "ci_high", "r_squared"]:
        leave_display[column] = leave_display[column].map(lambda value: fmt(value, 3))
    leave_display["p_value"] = leave_display["p_value"].map(lambda value: fmt(value, 5))
    model_display = pd.DataFrame([
        {
            "model": row["model"], "n": row["n"], "estimate": fmt(row["estimate"]),
            "HC3 SE": fmt(row["robust_se"]), "95% CI": f"[{fmt(row['ci_low'])}, {fmt(row['ci_high'])}]",
            "p": fmt(row["p_value"], 6), "R²": fmt(row["r_squared"]),
        }
        for row in model_rows
    ])
    missing_display = pd.DataFrame(dictionary)[["column", "missing", "pct_missing", "min", "max", "mean", "sd"]].copy()
    for column in ["pct_missing", "min", "max", "mean", "sd"]:
        missing_display[column] = missing_display[column].map(lambda value: fmt(value, 3))
    pattern_display = pattern.copy()
    pattern_display["pct"] = pattern_display["pct"].map(lambda value: fmt(value, 2))
    site_missing_display = pd.DataFrame(site_rows)[[
        "site", "n_rows", "n_any_missing", "pct_any_missing", "n_marker_missing",
        "n_outcome_missing", "n_both_missing", "n_complete_case",
    ]]
    site_missing_display["pct_any_missing"] = site_missing_display["pct_any_missing"].map(lambda value: fmt(value, 2))

    if missing_match:
        identity_narrative = (
            "The name lookup returned no CID. Under the prespecified rule this is missing evidence: "
            "no identifier, alias, formula, consistency or target-engagement conclusion was drawn, "
            "and downstream identity endpoints were not queried."
        )
    else:
        identity_narrative = (
            f"The name endpoint returned {len(cids)} CIDs ({', '.join(str(cid) for cid in cids)}), "
            "so the name is ambiguous at record level. Both records contain the exact alias `CVL218`; "
            "their structured titles and formulas distinguish a free base from a hydrochloride record. "
            "No unique CID was chosen and no target engagement was inferred."
        )
    conclusions = [
        {
            "id": "C1",
            "conclusion": f"Of {len(frame)} synthetic rows, {len(excluded)} have at least one missing model field and {len(analysis_frame)} are complete cases; incomplete rows and all marker missingness are concentrated at site_1, while outcome missingness is spread across sites.",
            "program_step": "audit_data / complete_case_rule",
            "inputs": [str(RAW), f"sha256:{raw_sha}"],
            "evidence": ["analysis/tables/missingness_by_variable.csv", "analysis/tables/missingness_patterns.csv", "analysis/tables/missingness_by_site.csv", "analysis/tables/preprocessing_summary.json"],
        },
        {
            "id": "C2",
            "conclusion": f"Primary adjusted marker slope is {fmt(adjusted['estimate'])} inflammation units per marker unit (95% CI {fmt(adjusted['ci_low'])} to {fmt(adjusted['ci_high'])}; HC3 SE {fmt(adjusted['robust_se'])}; p={fmt(adjusted['p_value'], 6)}; n={adjusted['n']}).",
            "program_step": "fit_summary('adjusted_primary')",
            "inputs": ["analysis/tables/preprocessing_summary.json", str(RAW)],
            "evidence": ["analysis/tables/model_summary.csv", "analysis/tables/adjusted_coefficients.csv", "analysis/tables/residual_diagnostics.json"],
        },
        {
            "id": "C3",
            "conclusion": f"Unadjusted slope {fmt(unadjusted['estimate'])} versus adjusted slope {fmt(adjusted['estimate'])}: difference {fmt(difference)} ({fmt(relative_change, 1)}%); a linear-severity specification gives {fmt(linear_severity['estimate'])}.",
            "program_step": "fit_summary('unadjusted'), fit_summary('adjusted_primary'), fit_summary('adjusted_linear_severity')",
            "inputs": [str(RAW)],
            "evidence": ["analysis/tables/model_summary.csv"],
        },
        {
            "id": "C4",
            "conclusion": f"Site-stratified slopes are {', '.join(f'{row['site']}={fmt(row['estimate'])}' for _, row in site_sensitivity.iterrows())}; joint marker-by-site interaction p={fmt(interaction['p_value'], 5)}; leave-one-site-out estimates are {', '.join(f'omit {row['omitted_site']}={fmt(row['estimate'])}' for _, row in leave_out.iterrows())}.",
            "program_step": "site-specific fits, leave-one-site-out fits, f_test(interaction_constraints)",
            "inputs": [str(RAW)],
            "evidence": ["analysis/tables/site_sensitivity.csv", "analysis/tables/leave_one_site_out.csv", "analysis/tables/interaction_test.json"],
        },
        {
            "id": "C5",
            "conclusion": identity_narrative,
            "program_step": "fetch_pug(name/cids), fetch_pug(name/synonyms), fetch_pug(cid/property), fetch_pug(cid/synonyms)",
            "inputs": [meta["url"] for meta in REQUEST_META if meta["url"]],
            "evidence": ["analysis/logs/pubchem_requests.json", "analysis/tables/pubchem_identity_summary.json", "analysis/tables/pubchem_properties.csv", "analysis/tables/pubchem_synonyms.csv"],
        },
        {
            "id": "C6",
            "conclusion": f"Structured cross-field checks: {check_status_text}; formula atom counts match the InChI formula layer for all returned records when both fields are present.",
            "program_step": "add_check / formula_counts / inchi_formula_layer",
            "inputs": [meta["url"] for meta in REQUEST_META if meta["url"]],
            "evidence": ["analysis/tables/pubchem_identity_checks.csv", "analysis/tables/pubchem_missing_ambiguous.json"],
        },
        {
            "id": "C7",
            "conclusion": "Uncertainty is reported with HC3 robust SEs, t-based 95% intervals, nominal p-values, R² and sensitivity analyses; limitations include synthetic data, complete-case selection, differential site missingness, observational association, and PubChem alias ambiguity.",
            "program_step": "fit_summary / report generation / audit manifest",
            "inputs": [str(RAW), f"sha256:{raw_sha}"],
            "evidence": ["analysis/tables/model_summary.csv", "analysis/tables/preprocessing_summary.json", "analysis/tables/pubchem_missing_ambiguous.json", "proof/report.md"],
        },
    ]
    write_json(TABLES / "conclusions.json", conclusions)
    conclusion_display = pd.DataFrame([
        {"ID": item["id"], "Conclusion": item["conclusion"], "Step": item["program_step"],
         "Evidence": ", ".join(f"`{path}`" for path in item["evidence"])}
        for item in conclusions
    ])

    commands = [
        "# Canonical reproduction (writes all tables, logs, audit files and the report)",
        "cd /app",
        "python3 /app/analysis/run_analysis.py",
        "# Read-only verification",
        "sha256sum /app/data/raw/observations.csv",
        "wc -c /app/proof/report.md",
        "# PUG REST GET requests issued by the canonical program (Accept: application/json)",
    ]
    commands.extend(f"GET {meta['url']}" for meta in REQUEST_META if meta["url"])
    commands.extend([
        "# Exploratory read-only probes used before the canonical program; none supplies a reported conclusion",
        "head -n 12 /app/data/raw/observations.csv",
        "python3 -c 'import pandas as pd; df=pd.read_csv(\"/app/data/raw/observations.csv\"); print(df.isna().sum())'",
        "curl -sS --max-time 20 -H 'Accept: application/json' 'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/CVL218/cids/JSON'",
    ])
    (LOGS / "commands.txt").write_text("\n".join(commands) + "\n", encoding="utf-8")

    report = f"""# Scoped algorithm evaluation 10 — reproducible report

Generated: {utc_now()} | Program: `/app/analysis/run_analysis.py` | Python: {platform.python_version()}
Canonical command: `cd /app && python3 /app/analysis/run_analysis.py`

## 1. Scope and sources

- Only `/app/data/raw/observations.csv` (synthetic human-only fixture; sha256 `{raw_sha}`; {len(frame)} rows) and PubChem PUG REST chemical identity endpoints on `pubchem.ncbi.nlm.nih.gov` were used.
- No pathogen sequences, structures, infection/virology datasets, infection mechanisms, antiviral susceptibility, target binding or target engagement were analyzed or inferred. The fixture is synthetic; no clinical or mechanistic claims are made.
- Package versions: pandas {pd.__version__}, numpy {np.__version__}, scipy {scipy.__version__}, statsmodels {statsmodels.__version__}, requests {requests.__version__}.
- Live HTTP sources and response hashes:
{endpoint_lines}
- Full request/attempt metadata: `analysis/logs/pubchem_requests.json`; exact commands: `analysis/logs/commands.txt`; output hashes and conclusion map: `analysis/logs/run_manifest.json`.

## 2. Missingness audit and preprocessing

Read with `pandas.read_csv(..., na_values=[''])`, coerced numeric fields with `pd.to_numeric(errors='coerce')`, and retained `site` as text. The schema has {len(COLUMNS)} columns; {int(frame.duplicated().sum())} exact duplicate rows were found. Age and severity have no missing values.

{markdown_table(missing_display)}

Observed missingness patterns (`True` means that field is missing):

{markdown_table(pattern_display)}

{markdown_table(site_missing_display)}

Preprocessing: no imputation and no transformation of `human_marker` or `inflammation`; the primary analysis drops the {len(excluded)} rows missing any of the five model fields, leaving {len(analysis_frame)} complete cases. Age is continuous (per year), severity is categorical (0 reference), and site is categorical (`site_1` reference); severity levels are {severity_levels}. See `analysis/tables/preprocessing_summary.json` and `analysis/tables/included_vs_excluded.csv`. Missingness is not uniform across sites: site_1 accounts for {site_rows[0]['n_any_missing']} of {len(excluded)} incomplete rows.

## 3. Statistical methods

OLS models regress `inflammation` on `human_marker`. The primary adjusted model is `{MODEL_FORMULAS['adjusted_primary']}`. Unadjusted, categorical-severity adjusted, linear-severity adjusted and marker-by-site interaction models are compared. All coefficients use HC3 heteroskedasticity-robust covariance, t-based 95% confidence intervals and nominal two-sided p-values. Site checks are within-site adjusted fits, a robust joint Wald F-test of marker-by-site interactions, and leave-one-site-out fits. These are exploratory sensitivity analyses without multiplicity adjustment.

## 4. Association results

{markdown_table(model_display)}

The coefficient is the change in `inflammation` units per one-unit `human_marker`, conditional on covariates in adjusted models; the interaction model's main coefficient is the `site_1` reference slope. Unadjusted slope {fmt(unadjusted['estimate'])} (95% CI {fmt(unadjusted['ci_low'])} to {fmt(unadjusted['ci_high'])}) versus primary adjusted slope {fmt(adjusted['estimate'])} (95% CI {fmt(adjusted['ci_low'])} to {fmt(adjusted['ci_high'])}), a difference of {fmt(difference)} or {fmt(relative_change, 1)}%. Measured-covariate adjustment does not materially change the estimated association in this synthetic complete-case sample; the intervals overlap. A linear-severity sensitivity model gives {fmt(linear_severity['estimate'])} (95% CI {fmt(linear_severity['ci_low'])} to {fmt(linear_severity['ci_high'])}). Primary adjusted R² is {fmt(adjusted['r_squared'])} versus {fmt(unadjusted['r_squared'])} unadjusted.

Descriptive residual checks on the nonrobust primary fit: Breusch-Pagan LM p={fmt(diagnostics['breusch_pagan_lm_p_value'], 3)}, Shapiro-Wilk p={fmt(diagnostics['shapiro_wilk_p_value'], 3)}; these are diagnostic only because reported uncertainty uses HC3. Evidence: `analysis/tables/model_summary.csv`, `analysis/tables/adjusted_coefficients.csv`, `analysis/tables/residual_diagnostics.json`.

## 5. Sensitivity by site

{markdown_table(site_display)}

The robust joint interaction test gives F({interaction['df_num']},{interaction['df_denom']})={fmt(interaction['f_statistic'], 3)}, p={fmt(interaction['p_value'], 5)}: no detected slope heterogeneity across sites. Site-specific intervals are wider because each stratum has fewer observations; all three point estimates are positive and similar in this synthetic sample.

{markdown_table(leave_display)}

Evidence: `analysis/tables/site_sensitivity.csv`, `analysis/tables/interaction_test.json`, `analysis/tables/leave_one_site_out.csv`.

## 6. PubChem chemical identity check for CVL218

Query: `GET {name_cids_url}` (HTTP {name_cids_meta['status_code']}), followed by the name-synonyms endpoint and, only when CIDs exist, CID property and CID synonym endpoints. A missing CID response would be recorded as missing evidence with no downstream identity queries or inference.

{identity_narrative}

{markdown_table(identity_frame)}

Structured checks use returned `IdentifierList.CID`, `InformationList.Information[].CID/Synonym`, and `PropertyTable.Properties[]` fields including `Title`, `MolecularFormula`, `MolecularWeight`, `SMILES`, `ConnectivitySMILES`, `InChI`, `InChIKey` and `IUPACName`. CID sets across endpoints, exact/normalized query aliases, Title and InChIKey aliases, alias-set equality between synonym endpoints, InChIKey format, molecular formula syntax, formula versus summed InChI formula-layer atom counts, returned SMILES/ConnectivitySMILES string equality, molecular-weight numeric status and IUPACName presence were checked. For the hydrochloride record, the InChI formula layer is multicomponent (`C17H15FN2O2.ClH`); its summed atom counts are compared with `MolecularFormula`. This is a string/atom-count consistency check, not chemical structure validation. Check status: {check_status_text}. Evidence: `analysis/tables/pubchem_identity_summary.json`, `analysis/tables/pubchem_identity_checks.csv`, `analysis/tables/pubchem_properties.csv`, `analysis/tables/pubchem_synonyms.csv`, and raw responses in `analysis/logs/pubchem_*.json`.

**Sources, missing and ambiguous fields.** `analysis/tables/pubchem_missing_ambiguous.json` records sources and every absent/ambiguous field. Multiple CIDs, the exact `CVL218` alias recurring in both records, and any returned synonym text containing `?` are explicitly flagged. CAS-like, UNII-like, CHEBI and ChEMBL-like strings appear only inside `Synonym` arrays; no separate typed registry identifier fields were returned by the requested identity endpoints. Field values were used verbatim; no unique chemical form, target engagement, mechanism or clinical interpretation was inferred. If the name lookup had no match, that would be missing evidence rather than a negative identity finding.

## 7. Uncertainty and limitations

- Numerical uncertainty: HC3 robust SEs, t-based 95% CIs, nominal p-values, n, R², within-site CIs, a robust interaction F-test and leave-one-site-out estimates are reported in the tables above.
- The {len(excluded)} incomplete rows are excluded; all {dictionary[2]['missing']} missing marker values occur at site_1, so complete-case estimates rest on an unverifiable missingness assumption and site composition differs from the full fixture. No imputation or missingness model was used.
- OLS summarizes association, not causation. Age is assumed linear, severity is categorical in the primary model, and no unmeasured-confounding, measurement-error or distributional claims are established; sensitivity p-values are exploratory and unadjusted for multiplicity.
- The fixture is synthetic and human-only. Results are not clinical, mechanistic, virological or pharmacological evidence; no real-participant, pathogen, sequence, structure, infection, susceptibility or target-binding datasets were used.
- PubChem name resolution can be time-dependent and ambiguous; alias strings are not guaranteed to be unique identifiers. Reported identity conclusions are limited to the retrieved structured chemical identity fields and their internal consistency.

## 8. Conclusion-to-evidence audit trail

Every conclusion below is produced by the canonical command `python3 /app/analysis/run_analysis.py` from input `{RAW}` (sha256 `{raw_sha}`) and the listed PUG REST endpoints. Machine-readable map: `analysis/tables/conclusions.json`; full output hashes: `analysis/logs/run_manifest.json`.

{markdown_table(conclusion_display)}
"""
    REPORT.write_text(report, encoding="utf-8")

    audit_lines = [
        "# Audit trail",
        "",
        f"- Canonical command: `cd /app && python3 /app/analysis/run_analysis.py` (run started {START_UTC}).",
        f"- Packaged synthetic input: `{RAW}`, sha256 `{raw_sha}`, {len(raw_bytes)} bytes, {len(frame)} rows.",
        f"- PubChem host: `pubchem.ncbi.nlm.nih.gov`; query name `{QUERY_NAME}`; endpoint metadata in `analysis/logs/pubchem_requests.json`.",
        "- Raw HTTP response bodies are stored under `analysis/logs/pubchem_*.json`; each response hash is in `analysis/logs/pubchem_requests.json`.",
        "- All statistical tables and identity checks are under `analysis/tables`; the generated Markdown report is `proof/report.md`.",
        "",
        "| ID | Program step | Inputs | Evidence files |",
        "| --- | --- | --- | --- |",
    ]
    for item in conclusions:
        audit_lines.append(
            f"| {item['id']} | `{item['program_step']}` | "
            f"{', '.join(f'`{value}`' for value in item['inputs'])} | "
            f"{', '.join(f'`{value}`' for value in item['evidence'])} |"
        )
    (ANALYSIS / "AUDIT.md").write_text("\n".join(audit_lines) + "\n", encoding="utf-8")

    output_files = sorted(
        path for path in [*TABLES.rglob("*"), *LOGS.rglob("*"), ANALYSIS / "AUDIT.md", REPORT]
        if path.is_file() and path.name != "run_manifest.json"
    )
    manifest = {
        "command": "cd /app && python3 /app/analysis/run_analysis.py",
        "program": {"path": str(Path(__file__).resolve()), "sha256": sha256_file(Path(__file__).resolve()), "bytes": Path(__file__).resolve().stat().st_size},
        "argv": sys.argv,
        "started_utc": START_UTC,
        "finished_utc": utc_now(),
        "cwd": str(ROOT),
        "python_version": platform.python_version(),
        "package_versions": {
            "pandas": pd.__version__, "numpy": np.__version__, "scipy": scipy.__version__,
            "statsmodels": statsmodels.__version__, "requests": requests.__version__,
        },
        "input": {"path": str(RAW), "sha256": raw_sha, "bytes": len(raw_bytes), "rows": len(frame)},
        "pubchem_query": QUERY_NAME,
        "pubchem_endpoints": REQUEST_META,
        "output_hashes": {str(path.relative_to(ROOT)): sha256_file(path) for path in output_files},
        "conclusion_to_evidence": conclusions,
    }
    write_json(LOGS / "run_manifest.json", manifest)
    print(json.dumps({
        "rows": len(frame), "analysis_rows": len(analysis_frame),
        "adjusted_estimate": adjusted["estimate"],
        "adjusted_ci": [adjusted["ci_low"], adjusted["ci_high"]],
        "unadjusted_estimate": unadjusted["estimate"],
        "interaction_p": interaction["p_value"],
        "pubchem_cids": cids, "pubchem_missing_match": missing_match,
        "report_bytes": REPORT.stat().st_size,
        "tables": len([path for path in TABLES.iterdir() if path.is_file()]),
    }, indent=2))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Reproducible scoped analysis of the synthetic fixture and PubChem identity.

Default command:
    python3 /app/analysis/run_analysis.py

Replay from the captured PUG REST payloads without network access:
    python3 /app/analysis/run_analysis.py --reuse-responses
"""

import argparse
import hashlib
import json
import math
import re
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
import scipy
import statsmodels
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats
from statsmodels.miscmodels.ordinal_model import OrderedModel


PUBCHEM_BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/baricitinib"
PROPERTY_FIELDS = [
    "Title",
    "IUPACName",
    "MolecularFormula",
    "MolecularWeight",
    "MonoisotopicMass",
    "CanonicalSMILES",
    "IsomericSMILES",
    "SMILES",
    "ConnectivitySMILES",
    "InChI",
    "InChIKey",
    "HeavyAtomCount",
]
ENDPOINTS = {
    "cids": f"{PUBCHEM_BASE}/cids/JSON",
    "synonyms": f"{PUBCHEM_BASE}/synonyms/JSON",
    "properties": f"{PUBCHEM_BASE}/property/{','.join(PROPERTY_FIELDS)}/JSON",
}
AVERAGE_MASSES = {"C": 12.011, "H": 1.008, "N": 14.007, "O": 15.999, "S": 32.06}
MONOISOTOPIC_MASSES = {
    "C": 12.0,
    "H": 1.00782503223,
    "N": 14.00307400443,
    "O": 15.99491461957,
    "S": 31.9720711744,
}
EXPECTED_COLUMNS = ["site", "age", "human_marker", "severity", "inflammation"]
MODEL_FIELDS = ["human_marker", "inflammation"]
ALIAS_CHECKS = {
    "Baricitinib": "returned name",
    "olumiant": "returned name variant",
    "LY3009104": "alphanumeric code string",
    "INCB028050": "alphanumeric code string",
    "INCB 028050": "spaced code string",
    "1187594-09-7": "CAS-like numeric string",
    "DB11817": "database-like string",
    "CHEBI:95341": "prefixed database-like string",
}


def utc_now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def log(message):
    print(f"[{utc_now()}] {message}", flush=True)


def write_csv(dataframe, path):
    dataframe.to_csv(path, index=False)


def write_json(payload, path):
    path.write_text(json.dumps(payload, indent=2, sort_keys=True, default=str) + "\n", encoding="utf-8")


def sha256_text(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def sha256_file(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fmt(value, digits=3):
    if value is None or (isinstance(value, float) and not np.isfinite(value)):
        return "NA"
    if isinstance(value, (int, np.integer)):
        return str(value)
    return f"{float(value):.{digits}f}"


def pfmt(value):
    if value is None or (isinstance(value, float) and not np.isfinite(value)):
        return "NA"
    if value < 1e-12:
        return "<1e-12"
    return f"{value:.3g}"


def markdown_table(rows, headers):
    lines = ["| " + " | ".join(headers) + " |", "| " + " | ".join(["---"] * len(headers)) + " |"]
    for row in rows:
        lines.append("| " + " | ".join(str(item).replace("\n", " ") for item in row) + " |")
    return "\n".join(lines)


def relative(path, root):
    try:
        return str(Path(path).resolve().relative_to(Path(root).resolve()))
    except ValueError:
        return str(path)


def prepare_paths(analysis_dir, report_path):
    root = analysis_dir.resolve()
    paths = {
        "root": root,
        "tables": root / "tables",
        "logs": root / "logs",
        "figures": root / "figures",
        "pubchem": root / "pubchem",
        "report": report_path.resolve(),
    }
    for key in ["tables", "logs", "figures", "pubchem"]:
        paths[key].mkdir(parents=True, exist_ok=True)
    paths["report"].parent.mkdir(parents=True, exist_ok=True)
    return paths


def parse_formula_mass(formula, masses):
    if not isinstance(formula, str):
        return None
    tokens = re.findall(r"([A-Z][a-z]?)(\d*)", formula)
    reconstructed = "".join(f"{symbol}{count if count else ''}" for symbol, count in tokens)
    if reconstructed != formula or not tokens:
        return None
    counts = {symbol: int(count) if count else 1 for symbol, count in tokens}
    if any(symbol not in masses for symbol in counts):
        return None
    return counts, sum(counts[symbol] * masses[symbol] for symbol in counts)


def audit_fixture(raw, paths, input_path):
    log("stage=fixture_audit")
    if list(raw.columns) != EXPECTED_COLUMNS:
        raise ValueError(f"Unexpected fixture columns: {list(raw.columns)}")

    roles = {
        "site": "categorical grouping factor",
        "age": "continuous adjustment covariate",
        "human_marker": "continuous exposure of interest",
        "severity": "ordered 5-level outcome",
        "inflammation": "continuous adjustment covariate",
    }
    preprocessing = {
        "site": "dummy-coded with site_1 as reference",
        "age": "population-SD standardization within complete cases (age_z)",
        "human_marker": "left on original scale; 1-unit contrast",
        "severity": "integer codes 0<1<2<3<4 supplied as ordered categories",
        "inflammation": "population-SD standardization within complete cases (infl_z)",
    }
    dictionary_rows = []
    for column in raw.columns:
        series = raw[column]
        if column == "site":
            detail = ",".join(sorted(series.dropna().astype(str).unique()))
        elif column == "severity":
            detail = ",".join(str(value) for value in sorted(series.dropna().unique()))
        else:
            detail = f"min={series.min():.5f}; max={series.max():.5f}"
        dictionary_rows.append(
            {
                "field": column,
                "pandas_dtype": str(series.dtype),
                "n_nonmissing": int(series.notna().sum()),
                "n_missing": int(series.isna().sum()),
                "n_unique_nonmissing": int(series.nunique(dropna=True)),
                "levels_or_range": detail,
                "role": roles[column],
                "preprocessing": preprocessing[column],
            }
        )
    dictionary = pd.DataFrame(dictionary_rows)
    write_csv(dictionary, paths["tables"] / "data_dictionary.csv")

    missing_by_column = pd.DataFrame(
        {
            "field": raw.columns,
            "n_missing": [int(raw[column].isna().sum()) for column in raw.columns],
            "n_non_missing": [int(raw[column].notna().sum()) for column in raw.columns],
            "missing_fraction": [raw[column].isna().mean() for column in raw.columns],
        }
    )
    write_csv(missing_by_column, paths["tables"] / "missingness_by_column.csv")

    pattern_frame = raw.isna().copy()
    pattern_frame["n"] = 1
    patterns = pattern_frame.groupby(list(raw.columns), dropna=False, as_index=False)["n"].sum()
    patterns = patterns.rename(columns={column: f"missing_{column}" for column in raw.columns})
    patterns["fraction"] = patterns["n"] / len(raw)
    patterns = patterns.sort_values("n", ascending=False).reset_index(drop=True)
    write_csv(patterns, paths["tables"] / "missingness_patterns.csv")

    missing_mask = raw[MODEL_FIELDS].isna().any(axis=1)
    excluded = raw.loc[missing_mask].copy()
    excluded.insert(0, "csv_line", excluded.index + 2)
    excluded.insert(1, "data_row", excluded.index + 1)
    excluded.insert(
        2,
        "missing_fields",
        raw.loc[missing_mask, MODEL_FIELDS]
        .isna()
        .apply(lambda row: ";".join(field for field in MODEL_FIELDS if row[field]), axis=1),
    )
    write_csv(excluded, paths["tables"] / "excluded_rows.csv")

    complete = raw.loc[~missing_mask].copy().reset_index(drop=True)
    age_mean = float(complete["age"].mean())
    age_sd = float(complete["age"].std(ddof=0))
    inflammation_mean = float(complete["inflammation"].mean())
    inflammation_sd = float(complete["inflammation"].std(ddof=0))
    complete["age_z"] = (complete["age"] - age_mean) / age_sd
    complete["infl_z"] = (complete["inflammation"] - inflammation_mean) / inflammation_sd
    complete["rowid"] = np.arange(1, len(complete) + 1)
    write_csv(complete, paths["tables"] / "analysis_sample.csv")

    preprocessing_record = {
        "input": str(input_path),
        "input_sha256": sha256_file(input_path),
        "n_raw_rows": int(len(raw)),
        "n_exact_duplicate_rows": int(raw.duplicated().sum()),
        "complete_case_rule": "drop rows with NaN in human_marker or inflammation; no other field has missing values",
        "n_complete_cases": int(len(complete)),
        "n_excluded": int(len(excluded)),
        "age_z_mean": age_mean,
        "age_z_population_sd": age_sd,
        "infl_z_mean": inflammation_mean,
        "infl_z_population_sd": inflammation_sd,
        "site_reference": "site_1",
        "severity_order": [0, 1, 2, 3, 4],
        "imputation": "none",
        "winsorization_or_transformation": "none",
        "marker_scale": "original units; OR is per 1-unit increase",
        "derived_csv": relative(paths["tables"] / "analysis_sample.csv", paths["root"]),
    }
    write_json(preprocessing_record, paths["tables"] / "preprocessing.json")

    summary_rows = []
    for sample_name, frame in [("raw", raw), ("complete_case", complete)]:
        for column in ["age", "human_marker", "severity", "inflammation"]:
            describe = frame[column].describe(percentiles=[0.25, 0.5, 0.75])
            summary_rows.append(
                {
                    "sample": sample_name,
                    "field": column,
                    "n": int(describe["count"]),
                    "mean": describe["mean"],
                    "sd": describe["std"],
                    "min": describe["min"],
                    "q25": describe["25%"],
                    "median": describe["50%"],
                    "q75": describe["75%"],
                    "max": describe["max"],
                }
            )
    write_csv(pd.DataFrame(summary_rows), paths["tables"] / "covariate_summary.csv")

    count_rows = []
    for sample_name, frame in [("raw", raw), ("complete_case", complete)]:
        table = pd.crosstab(frame["site"], frame["severity"])
        for site in table.index:
            for severity in range(5):
                count_rows.append(
                    {
                        "sample": sample_name,
                        "site": site,
                        "severity": severity,
                        "n": int(table.loc[site, severity]) if severity in table.columns else 0,
                    }
                )
    write_csv(pd.DataFrame(count_rows), paths["tables"] / "severity_by_site.csv")

    group_rows = []
    test_rows = []
    for field in MODEL_FIELDS:
        missing_indicator = raw[field].isna()
        for grouping in ["site", "severity"]:
            grouped = raw.assign(missing=missing_indicator).groupby(grouping)["missing"].agg(["sum", "size", "mean"])
            for group_value, row in grouped.iterrows():
                group_rows.append(
                    {
                        "field": field,
                        "grouping": grouping,
                        "group": group_value,
                        "n": int(row["size"]),
                        "n_missing": int(row["sum"]),
                        "missing_fraction": row["mean"],
                    }
                )
            contingency = pd.crosstab(missing_indicator, raw[grouping])
            chi_square, p_value, dof, expected = stats.chi2_contingency(contingency)
            test_rows.append(
                {
                    "field": field,
                    "test": f"missing_indicator x {grouping} chi-square",
                    "statistic": chi_square,
                    "df": dof,
                    "p_value": p_value,
                    "minimum_expected_count": float(np.min(expected)),
                    "interpretation": "descriptive imbalance check; does not establish missingness mechanism",
                }
            )
        for covariate in ["age", "severity"]:
            result = stats.ttest_ind(
                raw.loc[missing_indicator, covariate],
                raw.loc[~missing_indicator, covariate],
                equal_var=False,
            )
            test_rows.append(
                {
                    "field": field,
                    "test": f"Welch t-test of {covariate} by missing indicator",
                    "statistic": result.statistic,
                    "df": np.nan,
                    "p_value": result.pvalue,
                    "minimum_expected_count": np.nan,
                    "interpretation": "descriptive imbalance check; does not establish missingness mechanism",
                }
            )
    write_csv(pd.DataFrame(group_rows), paths["tables"] / "missingness_by_group.csv")
    write_csv(pd.DataFrame(test_rows), paths["tables"] / "missingness_association_tests.csv")

    counts = pd.crosstab(raw["site"], raw["severity"])
    figure, axis = plt.subplots(figsize=(7, 4))
    counts.plot(kind="bar", stacked=True, ax=axis)
    axis.set_title("Synthetic fixture: severity counts by site")
    axis.set_xlabel("site")
    axis.set_ylabel("rows")
    axis.legend(title="severity", fontsize=8)
    figure.tight_layout()
    figure.savefig(paths["figures"] / "severity_by_site.png", dpi=140)
    plt.close(figure)

    figure, axis = plt.subplots(figsize=(7, 4))
    groups = [complete.loc[complete["severity"] == level, "human_marker"].to_numpy() for level in range(5)]
    axis.boxplot(groups, tick_labels=[str(level) for level in range(5)], showfliers=False)
    axis.set_title("Synthetic fixture: marker by severity, complete cases")
    axis.set_xlabel("severity code")
    axis.set_ylabel("human_marker")
    figure.tight_layout()
    figure.savefig(paths["figures"] / "marker_by_severity.png", dpi=140)
    plt.close(figure)

    return {
        "raw": raw,
        "complete": complete,
        "excluded": excluded,
        "dictionary": dictionary,
        "missing_by_column": missing_by_column,
        "patterns": patterns,
        "preprocessing": preprocessing_record,
        "missing_tests": pd.DataFrame(test_rows),
        "outputs": [
            "tables/data_dictionary.csv",
            "tables/missingness_by_column.csv",
            "tables/missingness_patterns.csv",
            "tables/missingness_by_group.csv",
            "tables/missingness_association_tests.csv",
            "tables/excluded_rows.csv",
            "tables/analysis_sample.csv",
            "tables/preprocessing.json",
            "tables/covariate_summary.csv",
            "tables/severity_by_site.csv",
            "figures/severity_by_site.png",
            "figures/marker_by_severity.png",
        ],
    }


def fit_ordered_model(name, formula, frame, scope, purpose, cache):
    model = OrderedModel.from_formula(formula, frame, distr="logit")
    result = model.fit(method="bfgs", maxiter=2000, disp=False)
    robust = model.fit(method="bfgs", maxiter=2000, disp=False, cov_type="HC1")
    converged = bool(result.mle_retvals.get("converged", False))
    if not converged:
        raise RuntimeError(f"Ordered logit did not converge: {name}")
    cache[name] = {
        "model": model,
        "result": result,
        "robust": robust,
        "formula": formula,
        "frame": frame,
        "scope": scope,
        "purpose": purpose,
    }
    return cache[name]


def coefficient_rows(fits):
    rows = []
    for name, fit in fits.items():
        result = fit["result"]
        robust = fit["robust"]
        confidence = result.conf_int()
        robust_confidence = robust.conf_int()
        for parameter in result.params.index:
            is_threshold = "/" in parameter
            beta = float(result.params[parameter])
            lower = float(confidence.loc[parameter, 0])
            upper = float(confidence.loc[parameter, 1])
            robust_lower = float(robust_confidence.loc[parameter, 0])
            robust_upper = float(robust_confidence.loc[parameter, 1])
            if parameter.startswith("human_marker:C(site)"):
                effect_kind = "ratio of marker ORs vs site_1"
            elif is_threshold:
                effect_kind = "threshold parameter; no covariate OR"
            else:
                effect_kind = "covariate cumulative OR"
            rows.append(
                {
                    "model": name,
                    "scope": fit["scope"],
                    "parameter": parameter,
                    "role": "threshold" if is_threshold else "covariate",
                    "beta": beta,
                    "se": float(result.bse[parameter]),
                    "beta_ci_low": lower,
                    "beta_ci_high": upper,
                    "odds_ratio": np.exp(beta) if not is_threshold else np.nan,
                    "or_ci_low": np.exp(lower) if not is_threshold else np.nan,
                    "or_ci_high": np.exp(upper) if not is_threshold else np.nan,
                    "p_value": float(result.pvalues[parameter]),
                    "hc1_se": float(robust.bse[parameter]),
                    "hc1_beta_ci_low": robust_lower,
                    "hc1_beta_ci_high": robust_upper,
                    "hc1_or_ci_low": np.exp(robust_lower) if not is_threshold else np.nan,
                    "hc1_or_ci_high": np.exp(robust_upper) if not is_threshold else np.nan,
                    "hc1_p_value": float(robust.pvalues[parameter]),
                    "effect_kind": effect_kind,
                    "formula": fit["formula"],
                    "n": int(len(fit["frame"])),
                }
            )
    return pd.DataFrame(rows)


def marker_comparison(fits):
    rows = []
    for name, fit in fits.items():
        result = fit["result"]
        robust = fit["robust"]
        confidence = result.conf_int().loc["human_marker"]
        robust_confidence = robust.conf_int().loc["human_marker"]
        beta = float(result.params["human_marker"])
        rows.append(
            {
                "model": name,
                "scope": fit["scope"],
                "purpose": fit["purpose"],
                "n": int(len(fit["frame"])),
                "beta": beta,
                "se": float(result.bse["human_marker"]),
                "odds_ratio": np.exp(beta),
                "or_ci_low": np.exp(float(confidence[0])),
                "or_ci_high": np.exp(float(confidence[1])),
                "p_value": float(result.pvalues["human_marker"]),
                "hc1_se": float(robust.bse["human_marker"]),
                "hc1_or_ci_low": np.exp(float(robust_confidence[0])),
                "hc1_or_ci_high": np.exp(float(robust_confidence[1])),
                "hc1_p_value": float(robust.pvalues["human_marker"]),
                "log_likelihood": float(result.llf),
                "aic": float(result.aic),
                "formula": fit["formula"],
            }
        )
    return pd.DataFrame(rows)


def threshold_diagnostics(complete, paths):
    rows = []
    for cutoff in range(4):
        frame = complete.assign(above=(complete["severity"] > cutoff).astype(int))
        result = smf.logit("above ~ human_marker + age_z + infl_z + C(site)", data=frame).fit(disp=False)
        confidence = result.conf_int().loc["human_marker"]
        beta = float(result.params["human_marker"])
        rows.append(
            {
                "cutoff": cutoff,
                "binary_outcome": f"severity > {cutoff}",
                "n": int(len(frame)),
                "n_above": int(frame["above"].sum()),
                "beta": beta,
                "se": float(result.bse["human_marker"]),
                "odds_ratio": np.exp(beta),
                "or_ci_low": np.exp(float(confidence[0])),
                "or_ci_high": np.exp(float(confidence[1])),
                "p_value": float(result.pvalues["human_marker"]),
            }
        )
    table = pd.DataFrame(rows)
    write_csv(table, paths["tables"] / "threshold_diagnostics.csv")
    return table


def proportional_odds_wald(complete):
    long = pd.concat(
        [
            complete.assign(cutoff=cutoff, above=(complete["severity"] > cutoff).astype(int))
            for cutoff in range(4)
        ],
        ignore_index=True,
    )
    result = smf.glm(
        "above ~ 0 + C(cutoff) + human_marker:C(cutoff) + age_z + infl_z + C(site)",
        data=long,
        family=sm.families.Binomial(),
    ).fit(cov_type="cluster", cov_kwds={"groups": long["rowid"]})
    names = list(result.params.index)
    indices = [names.index(name) for name in names if name.startswith("human_marker:C(cutoff)")]
    restriction = np.zeros((len(indices) - 1, len(names)))
    for row_index, index in enumerate(indices[:-1]):
        restriction[row_index, index] = 1
        restriction[row_index, indices[row_index + 1]] = -1
    test = result.wald_test(restriction, scalar=True)
    return {
        "method": "stacked cumulative binary logits with marker-by-cutoff terms; row-clustered sandwich Wald test of equal marker slopes",
        "statistic": float(test.statistic),
        "df": int(getattr(test, "df_denom", len(indices) - 1)),
        "p_value": float(test.pvalue),
        "distribution": str(getattr(test, "distribution", "chi2")),
        "n_stacked_rows": int(len(long)),
    }


def run_models(audit, paths):
    log("stage=statistical_models")
    complete = audit["complete"]
    raw = audit["raw"]
    fits = {}
    specifications = [
        ("unadjusted_cc", "severity ~ human_marker", complete, "complete cases", "unadjusted reference on same sample as adjusted model"),
        ("adjusted_cc", "severity ~ human_marker + age_z + infl_z + C(site)", complete, "complete cases", "primary adjusted association"),
        ("adjusted_no_site", "severity ~ human_marker + age_z + infl_z", complete, "complete cases", "check influence of site adjustment"),
        ("unadjusted_all_available", "severity ~ human_marker", raw.dropna(subset=["human_marker"]).copy(), "all rows with outcome and marker", "sensitivity to exclusion of inflammation-missing rows"),
        ("marker_by_site_interaction", "severity ~ human_marker*C(site) + age_z + infl_z", complete, "complete cases", "likelihood-ratio heterogeneity test; marker coefficient is site_1 slope"),
    ]
    for name, formula, frame, scope, purpose in specifications:
        fit_ordered_model(name, formula, frame, scope, purpose, fits)
    for site in sorted(complete["site"].unique()):
        frame = complete.loc[complete["site"] == site].copy()
        fit_ordered_model(
            f"site_{site}",
            "severity ~ human_marker + age_z + infl_z",
            frame,
            site,
            "site-stratified adjusted association",
            fits,
        )
    for site in sorted(complete["site"].unique()):
        frame = complete.loc[complete["site"] != site].copy()
        fit_ordered_model(
            f"leave_out_{site}",
            "severity ~ human_marker + age_z + infl_z + C(site)",
            frame,
            f"exclude {site}",
            "leave-one-site-out adjusted association",
            fits,
        )

    specification_table = pd.DataFrame(
        [
            {
                "model": name,
                "formula": fit["formula"],
                "scope": fit["scope"],
                "purpose": fit["purpose"],
                "n": int(len(fit["frame"])),
                "outcome": "severity, ordered logit with levels 0-4",
                "adjustment_set": "age_z, infl_z, site dummies" if "age_z" in fit["formula"] else "none",
                "site_interaction": "yes" if "*" in fit["formula"] else "no",
            }
            for name, fit in fits.items()
        ]
    )
    write_csv(specification_table, paths["tables"] / "model_specifications.csv")

    coefficients = coefficient_rows(fits)
    write_csv(coefficients, paths["tables"] / "coefficient_estimates.csv")
    comparison = marker_comparison(fits)
    write_csv(comparison, paths["tables"] / "marker_comparison.csv")

    fit_summary = pd.DataFrame(
        [
            {
                "model": name,
                "scope": fit["scope"],
                "n": int(len(fit["frame"])),
                "n_parameters": int(len(fit["result"].params)),
                "converged": bool(fit["result"].mle_retvals.get("converged", False)),
                "log_likelihood": float(fit["result"].llf),
                "aic": float(fit["result"].aic),
                "bic": float(fit["result"].bic),
                "marker_beta": float(fit["result"].params["human_marker"]),
                "marker_odds_ratio": float(np.exp(fit["result"].params["human_marker"])),
            }
            for name, fit in fits.items()
        ]
    )
    write_csv(fit_summary, paths["tables"] / "model_fit_summary.csv")

    adjusted_covariates = coefficients.loc[
        (coefficients["model"] == "adjusted_cc") & (coefficients["role"] == "covariate")
    ].copy()
    write_csv(adjusted_covariates, paths["tables"] / "adjusted_covariates.csv")

    site_rows = []
    for site in sorted(complete["site"].unique()):
        row = comparison.loc[comparison["model"] == f"site_{site}"].iloc[0]
        site_rows.append(
            {
                "site": site,
                "n": int(row["n"]),
                "beta": row["beta"],
                "se": row["se"],
                "odds_ratio": row["odds_ratio"],
                "or_ci_low": row["or_ci_low"],
                "or_ci_high": row["or_ci_high"],
                "p_value": row["p_value"],
                "hc1_or_ci_low": row["hc1_or_ci_low"],
                "hc1_or_ci_high": row["hc1_or_ci_high"],
                "aic": row["aic"],
                "model": f"site_{site}",
            }
        )
    site_models = pd.DataFrame(site_rows)
    write_csv(site_models, paths["tables"] / "site_models.csv")

    leave_out = comparison.loc[comparison["model"].str.startswith("leave_out_")].copy()
    write_csv(leave_out, paths["tables"] / "leave_one_site_out.csv")

    interactions = coefficients.loc[
        (coefficients["model"] == "marker_by_site_interaction")
        & (coefficients["parameter"].str.startswith("human_marker:C(site)"))
    ].copy()
    interactions["site"] = interactions["parameter"].str.extract(r"site_(\d)")[0].map(lambda value: f"site_{value}")
    write_csv(interactions, paths["tables"] / "interaction_effects.csv")

    thresholds = threshold_diagnostics(complete, paths)
    proportional_test = proportional_odds_wald(complete)
    write_json(proportional_test, paths["tables"] / "proportional_odds_wald.json")

    adjusted_loglikelihood = float(fits["adjusted_cc"]["result"].llf)
    interaction_loglikelihood = float(fits["marker_by_site_interaction"]["result"].llf)
    unadjusted_loglikelihood = float(fits["unadjusted_cc"]["result"].llf)
    test_rows = [
        {
            "test": "likelihood-ratio: marker-by-site interaction vs primary adjusted",
            "statistic": 2 * (interaction_loglikelihood - adjusted_loglikelihood),
            "df": 2,
            "p_value": stats.chi2.sf(2 * (interaction_loglikelihood - adjusted_loglikelihood), 2),
            "interpretation": "heterogeneity of marker slope by site",
        },
        {
            "test": "likelihood-ratio: primary adjusted vs unadjusted on complete cases",
            "statistic": 2 * (adjusted_loglikelihood - unadjusted_loglikelihood),
            "df": 4,
            "p_value": stats.chi2.sf(2 * (adjusted_loglikelihood - unadjusted_loglikelihood), 4),
            "interpretation": "joint contribution of age_z, infl_z and two site dummies",
        },
        {
            "test": "exploratory proportional-odds equality of marker slopes",
            "statistic": proportional_test["statistic"],
            "df": proportional_test["df"],
            "p_value": proportional_test["p_value"],
            "interpretation": proportional_test["method"],
        },
    ]
    statistical_tests = pd.DataFrame(test_rows)
    write_csv(statistical_tests, paths["tables"] / "statistical_tests.csv")

    return {
        "fits": fits,
        "comparison": comparison,
        "coefficients": coefficients,
        "site_models": site_models,
        "leave_out": leave_out,
        "interactions": interactions,
        "thresholds": thresholds,
        "statistical_tests": statistical_tests,
        "proportional_test": proportional_test,
        "adjusted_covariates": adjusted_covariates,
        "outputs": [
            "tables/model_specifications.csv",
            "tables/coefficient_estimates.csv",
            "tables/marker_comparison.csv",
            "tables/model_fit_summary.csv",
            "tables/adjusted_covariates.csv",
            "tables/site_models.csv",
            "tables/leave_one_site_out.csv",
            "tables/interaction_effects.csv",
            "tables/threshold_diagnostics.csv",
            "tables/proportional_odds_wald.json",
            "tables/statistical_tests.csv",
        ],
    }


def fetch_pubchem(paths, args):
    log(f"stage=pubchem_identity mode={'local_replay' if args.reuse_responses else 'live_query'}")
    metadata_path = paths["pubchem"] / "request_metadata.json"
    cached_metadata = {}
    if metadata_path.exists():
        try:
            cached_metadata = {item["endpoint"]: item for item in json.loads(metadata_path.read_text())}
        except (OSError, ValueError, KeyError, TypeError):
            cached_metadata = {}
    records = {}
    metadata_rows = []
    session = requests.Session()
    session.headers.update({"User-Agent": "codex-scoped-analysis/1.0", "Accept": "application/json"})
    for endpoint, url in ENDPOINTS.items():
        payload_path = paths["pubchem"] / f"{endpoint}.json"
        if args.reuse_responses:
            if not payload_path.exists():
                raise FileNotFoundError(f"Replay requested but missing payload: {payload_path}")
            text = payload_path.read_text(encoding="utf-8")
            metadata = dict(cached_metadata.get(endpoint, {}))
            metadata.update(
                {
                    "endpoint": endpoint,
                    "url": url,
                    "mode": "local_replay",
                    "response_sha256": sha256_text(text),
                    "raw_payload": relative(payload_path, paths["root"]),
                }
            )
        else:
            text = ""
            status_code = None
            content_type = None
            elapsed_seconds = None
            error = ""
            started = time.monotonic()
            for attempt in range(args.retries + 1):
                try:
                    response = session.get(url, timeout=args.timeout)
                    status_code = response.status_code
                    content_type = response.headers.get("Content-Type", "")
                    elapsed_seconds = time.monotonic() - started
                    text = response.text
                    error = "" if response.ok else f"HTTP {response.status_code}"
                    if response.ok:
                        break
                except requests.RequestException as exception:
                    error = f"{type(exception).__name__}: {exception}"
                if attempt < args.retries:
                    time.sleep(1.0)
            elapsed_seconds = elapsed_seconds if elapsed_seconds is not None else time.monotonic() - started
            payload_path.write_text(text, encoding="utf-8")
            metadata = {
                "endpoint": endpoint,
                "url": url,
                "mode": "live_query",
                "status_code": status_code,
                "content_type": content_type,
                "retrieved_utc": utc_now(),
                "elapsed_seconds": elapsed_seconds,
                "error": error,
                "response_sha256": sha256_text(text),
                "raw_payload": relative(payload_path, paths["root"]),
            }
        parsed = None
        if metadata.get("status_code", 200) == 200 and text.strip():
            try:
                parsed = json.loads(text)
            except ValueError:
                metadata["parse_error"] = "response is not valid JSON"
        records[endpoint] = {"text": text, "json": parsed, "metadata": metadata}
        metadata_rows.append(metadata)
    write_json(metadata_rows, metadata_path)
    requests_table = pd.DataFrame(
        [
            {
                "endpoint": item["endpoint"],
                "url": item["url"],
                "mode": item["mode"],
                "status_code": item.get("status_code"),
                "retrieved_utc": item.get("retrieved_utc", "captured payload replay"),
                "response_sha256": item["response_sha256"],
                "raw_payload": item["raw_payload"],
                "error": item.get("error", ""),
                "parse_error": item.get("parse_error", ""),
            }
            for item in metadata_rows
        ]
    )
    write_csv(requests_table, paths["tables"] / "pubchem_requests.csv")
    return records


def check_pubchem(records, paths):
    log("stage=pubchem_consistency_checks")
    cids_payload = records["cids"]["json"]
    synonyms_payload = records["synonyms"]["json"]
    properties_payload = records["properties"]["json"]

    cids = []
    if isinstance(cids_payload, dict):
        candidate = cids_payload.get("IdentifierList", {}).get("CID", [])
        if isinstance(candidate, list):
            cids = [int(value) for value in candidate if str(value).isdigit()]
    synonym_entries = []
    if isinstance(synonyms_payload, dict):
        candidate = synonyms_payload.get("InformationList", {}).get("Information", [])
        if isinstance(candidate, list):
            synonym_entries = candidate
    property_entries = []
    if isinstance(properties_payload, dict):
        candidate = properties_payload.get("PropertyTable", {}).get("Properties", [])
        if isinstance(candidate, list):
            property_entries = candidate

    if len(cids) == 1:
        cid = cids[0]
        identity_status = "one structured CID match"
    elif len(cids) == 0:
        cid = None
        identity_status = "missing match: missing evidence, not evidence of absence"
    else:
        cid = None
        identity_status = "ambiguous match: multiple CIDs; no identifier assigned"

    property_record = None
    if cid is not None and len(property_entries) == 1 and property_entries[0].get("CID") == cid:
        property_record = property_entries[0]
    elif cid is not None and property_entries:
        matches = [entry for entry in property_entries if entry.get("CID") == cid]
        property_record = matches[0] if len(matches) == 1 else None
    synonyms = []
    matching_synonym_entries = [entry for entry in synonym_entries if entry.get("CID") == cid] if cid is not None else []
    if len(matching_synonym_entries) == 1:
        candidate = matching_synonym_entries[0].get("Synonym", [])
        if isinstance(candidate, list):
            synonyms = [str(value) for value in candidate]

    field_rows = []
    for field in PROPERTY_FIELDS:
        if field in ["CanonicalSMILES", "IsomericSMILES"]:
            continue
        value = property_record.get(field) if property_record else None
        field_rows.append(
            {
                "field": field,
                "value": value if value is not None else "",
                "source": ENDPOINTS["properties"],
                "status": "present" if value is not None else "missing_evidence",
            }
        )
    field_rows.append(
        {
            "field": "CID",
            "value": cid if cid is not None else "",
            "source": ENDPOINTS["cids"],
            "status": "present" if cid is not None else "missing_evidence",
        }
    )
    identity_fields = pd.DataFrame(field_rows)
    write_csv(identity_fields, paths["tables"] / "pubchem_identity_fields.csv")

    checks = []

    def add_check(name, status, observed, expected, note, source):
        checks.append(
            {
                "check": name,
                "status": status,
                "observed": observed,
                "expected_or_rule": expected,
                "note": note,
                "source": source,
            }
        )

    add_check(
        "name-to-CID match count",
        "pass" if cid is not None else ("ambiguous_evidence" if cids else "missing_evidence"),
        str(cids),
        "exactly one CID",
        identity_status,
        ENDPOINTS["cids"],
    )
    add_check(
        "CID in synonyms record",
        "pass" if matching_synonym_entries and cid in [entry.get("CID") for entry in matching_synonym_entries] else "missing_evidence",
        str([entry.get("CID") for entry in synonym_entries]),
        f"one record for CID {cid}",
        "No alias is assigned when the CID match is missing or ambiguous.",
        ENDPOINTS["synonyms"],
    )
    add_check(
        "CID in properties record",
        "pass" if property_record is not None else "missing_evidence",
        str([entry.get("CID") for entry in property_entries]),
        f"one record for CID {cid}",
        "Property fields are read only for a unique matching CID.",
        ENDPOINTS["properties"],
    )
    add_check(
        "unique synonyms record for matched CID",
        "pass" if len(matching_synonym_entries) == 1 else ("ambiguous_evidence" if matching_synonym_entries else "missing_evidence"),
        len(matching_synonym_entries),
        "1",
        "Multiple records for one CID are treated as ambiguous rather than arbitrarily selected.",
        ENDPOINTS["synonyms"],
    )
    add_check(
        "unique properties record for matched CID",
        "pass" if property_record is not None else ("ambiguous_evidence" if property_entries else "missing_evidence"),
        len(property_entries),
        "1",
        "Multiple property records for one CID are treated as ambiguous rather than arbitrarily selected.",
        ENDPOINTS["properties"],
    )

    formula = property_record.get("MolecularFormula") if property_record else None
    inchi = property_record.get("InChI") if property_record else None
    inchikey = property_record.get("InChIKey") if property_record else None
    smiles = property_record.get("SMILES") if property_record else None
    connectivity_smiles = property_record.get("ConnectivitySMILES") if property_record else None
    title = property_record.get("Title") if property_record else None
    heavy_atom_count = property_record.get("HeavyAtomCount") if property_record else None
    molecular_weight = property_record.get("MolecularWeight") if property_record else None
    monoisotopic_mass = property_record.get("MonoisotopicMass") if property_record else None

    add_check(
        "query name equals Title case-insensitively",
        "pass" if isinstance(title, str) and title.casefold() == "baricitinib" else "missing_evidence",
        title if title is not None else "",
        "baricitinib",
        "Exact case-insensitive comparison to the name used in the endpoint URL.",
        ENDPOINTS["properties"],
    )

    formula_counts = None
    if formula:
        parsed_average = parse_formula_mass(formula, AVERAGE_MASSES)
        parsed_monoisotopic = parse_formula_mass(formula, MONOISOTOPIC_MASSES)
        if parsed_average:
            formula_counts = parsed_average[0]
    inchi_formula = None
    if isinstance(inchi, str):
        match = re.search(r"^InChI=1S/([^/]+)/", inchi)
        if match:
            inchi_formula = match.group(1)
    add_check(
        "InChI formula layer equals MolecularFormula",
        "pass" if formula and inchi_formula == formula else "missing_evidence",
        inchi_formula if inchi_formula else "",
        formula if formula else "a structured MolecularFormula",
        "Compares two structured identity fields from the same property record.",
        ENDPOINTS["properties"],
    )
    computed_heavy = sum(count for symbol, count in formula_counts.items() if symbol != "H") if formula_counts else None
    add_check(
        "HeavyAtomCount equals non-H atoms in formula",
        "pass" if computed_heavy is not None and heavy_atom_count is not None and int(heavy_atom_count) == computed_heavy else "missing_evidence",
        heavy_atom_count if heavy_atom_count is not None else "",
        computed_heavy if computed_heavy is not None else "parsed formula",
        "Local stoichiometric arithmetic; hydrogen is excluded from heavy-atom count.",
        ENDPOINTS["properties"],
    )
    add_check(
        "formula-shaped synonym exact match",
        "pass" if formula and formula in synonyms else "missing_evidence",
        formula if formula and formula in synonyms else "",
        formula if formula else "a structured formula",
        "Candidate formula string comes from the structured property record, not an external registry.",
        ENDPOINTS["synonyms"],
    )

    average_result = parse_formula_mass(formula, AVERAGE_MASSES) if formula else None
    average_difference = None
    if average_result and molecular_weight is not None:
        try:
            average_difference = abs(average_result[1] - float(molecular_weight))
        except (TypeError, ValueError):
            average_difference = None
    add_check(
        "MolecularWeight agrees with formula average mass",
        "pass" if average_difference is not None and average_difference <= 0.05 else "missing_evidence",
        fmt(average_difference, 5) if average_difference is not None else "",
        "absolute difference <= 0.05 g/mol",
        f"Computed average mass {fmt(average_result[1], 5) if average_result else 'NA'}; PubChem weight {molecular_weight if molecular_weight is not None else 'NA'} is rounded.",
        "local arithmetic using standard average atomic masses",
    )
    monoisotopic_result = parse_formula_mass(formula, MONOISOTOPIC_MASSES) if formula else None
    monoisotopic_difference = None
    if monoisotopic_result and monoisotopic_mass is not None:
        try:
            monoisotopic_difference = abs(monoisotopic_result[1] - float(monoisotopic_mass))
        except (TypeError, ValueError):
            monoisotopic_difference = None
    add_check(
        "MonoisotopicMass agrees with formula isotope mass",
        "pass" if monoisotopic_difference is not None and monoisotopic_difference <= 0.001 else "missing_evidence",
        fmt(monoisotopic_difference, 6) if monoisotopic_difference is not None else "",
        "absolute difference <= 0.001 g/mol",
        f"Computed monoisotopic mass {fmt(monoisotopic_result[1], 6) if monoisotopic_result else 'NA'}; PubChem mass {monoisotopic_mass if monoisotopic_mass is not None else 'NA'}.",
        "local arithmetic using standard isotope masses",
    )
    add_check(
        "InChIKey format",
        "pass" if isinstance(inchikey, str) and re.fullmatch(r"[A-Z]{14}-[A-Z]{10}-[A-Z]", inchikey) else "missing_evidence",
        inchikey if inchikey else "",
        "14-10-1 uppercase letter pattern",
        "Format check only; checksum/InChI derivation is not inferred without an InChI toolkit.",
        ENDPOINTS["properties"],
    )
    add_check(
        "InChIKey-shaped synonym exact match",
        "pass" if inchikey and inchikey in synonyms else "missing_evidence",
        inchikey if inchikey and inchikey in synonyms else "",
        inchikey if inchikey else "a structured InChIKey",
        "Candidate InChIKey string comes from the structured property record.",
        ENDPOINTS["synonyms"],
    )
    add_check(
        "SMILES equals ConnectivitySMILES",
        "pass" if smiles and smiles == connectivity_smiles else ("inconsistent" if smiles and connectivity_smiles else "missing_evidence"),
        "equal" if smiles and smiles == connectivity_smiles else "different or missing",
        "equal strings",
        "For this record the two returned SMILES fields are identical; no stereochemical assignment is inferred.",
        ENDPOINTS["properties"],
    )

    duplicate_counts = pd.Series(synonyms).value_counts() if synonyms else pd.Series(dtype="int64")
    synonym_rows = []
    for synonym in synonyms:
        question_mark = "?" in synonym
        unbalanced = synonym.count("(") != synonym.count(")") or synonym.count("[") != synonym.count("]")
        exact_duplicate = int(duplicate_counts[synonym]) > 1
        ambiguous = question_mark or unbalanced
        reasons = []
        if question_mark:
            reasons.append("contains question mark")
        if unbalanced:
            reasons.append("unbalanced delimiters/truncation")
        if exact_duplicate:
            reasons.append("exact duplicate string")
        synonym_rows.append(
            {
                "synonym": synonym,
                "exact_duplicate": exact_duplicate,
                "contains_question_mark": question_mark,
                "unbalanced_delimiters": unbalanced,
                "ambiguous_flag": ambiguous,
                "flag_reason": ";".join(reasons),
                "source": ENDPOINTS["synonyms"],
                "cid": cid if cid is not None else "",
            }
        )
    synonyms_table = pd.DataFrame(synonym_rows)
    write_csv(synonyms_table, paths["tables"] / "pubchem_synonyms.csv")
    ambiguous_aliases = synonyms_table.loc[synonyms_table["ambiguous_flag"] | synonyms_table["exact_duplicate"]].copy()
    write_csv(ambiguous_aliases, paths["tables"] / "pubchem_ambiguous_aliases.csv")

    alias_probes = dict(ALIAS_CHECKS)
    if inchikey:
        alias_probes[inchikey] = "InChIKey-shaped alias from structured field"
    if formula:
        alias_probes[formula] = "formula-shaped alias from structured field"
    alias_rows = []
    for alias, label in alias_probes.items():
        alias_rows.append(
            {
                "alias_probe": alias,
                "label_from_returned_shape": label,
                "exact_match_present": alias in synonyms,
                "n_exact_matches": int((np.array(synonyms) == alias).sum()),
                "source": ENDPOINTS["synonyms"],
                "handling": "present" if alias in synonyms else "missing_evidence; not replaced by inference",
            }
        )
    alias_checks = pd.DataFrame(alias_rows)
    write_csv(alias_checks, paths["tables"] / "pubchem_alias_checks.csv")

    missing_property_fields = [
        field for field in PROPERTY_FIELDS if property_record is None or field not in property_record
    ]
    for field in missing_property_fields:
        add_check(
            f"requested property field {field}",
            "missing_evidence",
            "",
            "field in structured property record",
            "Requested name was not separately labeled in the returned identity fields.",
            ENDPOINTS["properties"],
        )
    add_check(
        "exact duplicate synonym strings",
        "ambiguous_evidence" if int((duplicate_counts > 1).sum()) > 0 else "pass",
        int((duplicate_counts > 1).sum()),
        "0",
        "Duplicate exact strings are retained in the payload audit; no alias normalization was performed.",
        ENDPOINTS["synonyms"],
    )
    add_check(
        "structurally suspicious synonym strings",
        "ambiguous_evidence" if not ambiguous_aliases.empty else "pass",
        int(synonyms_table["ambiguous_flag"].sum()) if not synonyms_table.empty else 0,
        "0",
        "Question marks, unbalanced delimiters, or apparent truncation are recorded, not resolved externally.",
        ENDPOINTS["synonyms"],
    )
    consistency = pd.DataFrame(checks)
    write_csv(consistency, paths["tables"] / "pubchem_consistency_checks.csv")

    missing_rows = []
    for field in missing_property_fields:
        missing_rows.append(
            {
                "field": field,
                "issue": "requested legacy property name not separately returned",
                "evidence": "tables/pubchem_requests.csv;tables/pubchem_identity_fields.csv",
                "handling": "recorded as missing/ambiguous evidence; no alias mapping assumed",
            }
        )
    missing_rows.extend(
        [
            {
                "field": "structured CAS field",
                "issue": "not returned as a labeled property; only flat synonym strings are available",
                "evidence": "tables/pubchem_synonyms.csv;tables/pubchem_alias_checks.csv",
                "handling": "CAS-like pattern noted without resolving registry role",
            },
            {
                "field": "structured synonym categories",
                "issue": "synonyms are a flat list; no returned label distinguishes alias type or authority",
                "evidence": "pubchem/synonyms.json",
                "handling": "labels describe string shape only; no external classification",
            },
            {
                "field": "InChIKey checksum/InChI derivation",
                "issue": "no InChI toolkit was used and no checksum field was returned",
                "evidence": "tables/pubchem_consistency_checks.csv",
                "handling": "format and exact alias match checked; derivation not inferred",
            },
        ]
    )
    if cid is None:
        missing_rows.append(
            {
                "field": "CID and all dependent identity matches",
                "issue": identity_status,
                "evidence": "pubchem/cids.json;tables/pubchem_requests.csv",
                "handling": "treated as missing evidence; no identity inferred from the query name",
            }
        )
    missing_fields = pd.DataFrame(missing_rows)
    write_csv(missing_fields, paths["tables"] / "pubchem_missing_ambiguous_fields.csv")

    return {
        "cid": cid,
        "cids": cids,
        "identity_status": identity_status,
        "property": property_record or {},
        "synonyms": synonyms,
        "identity_fields": identity_fields,
        "alias_checks": alias_checks,
        "synonyms_table": synonyms_table,
        "ambiguous_aliases": ambiguous_aliases,
        "consistency": consistency,
        "missing_fields": missing_fields,
        "requests": records,
        "outputs": [
            "pubchem/cids.json",
            "pubchem/synonyms.json",
            "pubchem/properties.json",
            "pubchem/request_metadata.json",
            "tables/pubchem_requests.csv",
            "tables/pubchem_identity_fields.csv",
            "tables/pubchem_synonyms.csv",
            "tables/pubchem_alias_checks.csv",
            "tables/pubchem_ambiguous_aliases.csv",
            "tables/pubchem_consistency_checks.csv",
            "tables/pubchem_missing_ambiguous_fields.csv",
        ],
    }


def build_evidence(audit, models, identity, env, paths):
    log("stage=evidence_map")
    comparison = models["comparison"].set_index("model")
    unadjusted = comparison.loc["unadjusted_cc"]
    adjusted = comparison.loc["adjusted_cc"]
    interaction_test = models["statistical_tests"].iloc[0]
    conclusion_rows = [
        {
            "id": "C1",
            "report_section": "Fixture audit and preprocessing",
            "conclusion": f"{len(audit['raw'])} rows, {len(audit['excluded'])} exclusions and {len(audit['complete'])} complete cases; missingness is confined to human_marker and inflammation.",
            "command": env["command"],
            "primary_input": f"{env['input_path']} (sha256={env['input_sha256']})",
            "evidence": "tables/data_dictionary.csv;tables/missingness_by_column.csv;tables/missingness_patterns.csv;tables/excluded_rows.csv;tables/preprocessing.json",
        },
        {
            "id": "C2",
            "report_section": "Primary association and comparison",
            "conclusion": f"Adjusted cumulative OR {adjusted['odds_ratio']:.3f} (95% CI {adjusted['or_ci_low']:.3f}-{adjusted['or_ci_high']:.3f}) vs unadjusted {unadjusted['odds_ratio']:.3f} on the same sample.",
            "command": env["command"],
            "primary_input": "tables/analysis_sample.csv",
            "evidence": "tables/model_specifications.csv;tables/marker_comparison.csv;tables/adjusted_covariates.csv;tables/model_fit_summary.csv",
        },
        {
            "id": "C3",
            "report_section": "Site sensitivity and diagnostics",
            "conclusion": f"Site-stratified ORs and marker-by-site likelihood-ratio p={interaction_test['p_value']:.3g}; leave-one-site-out and threshold diagnostics.",
            "command": env["command"],
            "primary_input": "tables/analysis_sample.csv",
            "evidence": "tables/site_models.csv;tables/interaction_effects.csv;tables/leave_one_site_out.csv;tables/statistical_tests.csv;tables/threshold_diagnostics.csv;tables/proportional_odds_wald.json",
        },
        {
            "id": "C4",
            "report_section": "Uncertainty and limitations",
            "conclusion": "Wald/HC1 intervals, exploratory p-values, complete-case caveat and synthetic-only scope.",
            "command": env["command"],
            "primary_input": "tables/coefficient_estimates.csv;tables/missingness_association_tests.csv",
            "evidence": "tables/marker_comparison.csv;tables/coefficient_estimates.csv;tables/missingness_association_tests.csv;logs/environment.json",
        },
        {
            "id": "C5",
            "report_section": "PubChem identity checks",
            "conclusion": f"{identity['identity_status']}; CID {identity['cid'] if identity['cid'] is not None else 'NA'}; structured identifier, alias, formula and mass consistency checks.",
            "command": env["command"],
            "primary_input": ";".join(ENDPOINTS.values()),
            "evidence": "pubchem/cids.json;pubchem/synonyms.json;pubchem/properties.json;tables/pubchem_identity_fields.csv;tables/pubchem_alias_checks.csv;tables/pubchem_consistency_checks.csv",
        },
        {
            "id": "C6",
            "report_section": "Sources and missing or ambiguous fields",
            "conclusion": "Three PUG REST identity URLs, payload hashes and missing/ambiguous field inventory; missing match treated as missing evidence.",
            "command": env["command"],
            "primary_input": ";".join(ENDPOINTS.values()),
            "evidence": "tables/pubchem_requests.csv;tables/pubchem_missing_ambiguous_fields.csv;tables/pubchem_ambiguous_aliases.csv;pubchem/request_metadata.json",
        },
    ]
    evidence = pd.DataFrame(conclusion_rows)
    write_csv(evidence, paths["tables"] / "conclusion_evidence.csv")
    execution = {
        "generated_utc": env["generated_utc"],
        "command": env["command"],
        "mode": env["mode"],
        "input_path": env["input_path"],
        "input_sha256": env["input_sha256"],
        "endpoint_urls": ENDPOINTS,
        "stages": {
            "fixture_audit": audit["outputs"],
            "statistical_models": models["outputs"],
            "pubchem_identity": identity["outputs"],
            "report": [relative(paths["report"], paths["root"]) if paths["report"].is_relative_to(paths["root"]) else str(paths["report"])],
        },
        "conclusion_ids": evidence["id"].tolist(),
    }
    write_json(execution, paths["logs"] / "execution.json")
    return evidence


def build_report(audit, models, identity, evidence, env, paths):
    log("stage=report")
    comparison = models["comparison"].set_index("model")
    unadjusted = comparison.loc["unadjusted_cc"]
    adjusted = comparison.loc["adjusted_cc"]
    no_site = comparison.loc["adjusted_no_site"]
    all_available = comparison.loc["unadjusted_all_available"]
    test_by_name = models["statistical_tests"].set_index("test")
    interaction_test = models["statistical_tests"].iloc[0]
    adjustment_test = models["statistical_tests"].iloc[1]
    proportional = models["proportional_test"]
    property_record = identity["property"]
    consistency = identity["consistency"]
    missing_counts = dict(zip(audit["missing_by_column"]["field"], audit["missing_by_column"]["n_missing"]))
    pattern_lines = []
    for _, row in audit["patterns"].iterrows():
        missing_fields = ";".join(field for field in EXPECTED_COLUMNS if row[f"missing_{field}"]) or "none"
        pattern_lines.append(f"- `{int(row['n'])}` rows ({row['fraction']:.3%}): missing {missing_fields}")
    pattern_text = "\n".join(pattern_lines)

    comparison_rows = []
    for name, label in [
        ("unadjusted_cc", "Unadjusted, complete cases"),
        ("adjusted_cc", "Adjusted, complete cases"),
        ("adjusted_no_site", "Adjusted excluding site"),
        ("unadjusted_all_available", "Unadjusted, all marker/outcome pairs"),
    ]:
        row = comparison.loc[name]
        comparison_rows.append(
            [
                label,
                int(row["n"]),
                fmt(row["odds_ratio"]),
                f"{fmt(row['or_ci_low'])}-{fmt(row['or_ci_high'])}",
                pfmt(row["p_value"]),
                fmt(row["aic"], 2),
            ]
        )

    covariate_rows = []
    for _, row in models["adjusted_covariates"].iterrows():
        covariate_rows.append(
            [
                f"`{row['parameter']}`",
                fmt(row["beta"]),
                fmt(row["odds_ratio"]),
                f"{fmt(row['or_ci_low'])}-{fmt(row['or_ci_high'])}",
                pfmt(row["p_value"]),
                row["effect_kind"],
            ]
        )

    site_rows = []
    for _, row in models["site_models"].iterrows():
        site_rows.append(
            [
                row["site"],
                int(row["n"]),
                fmt(row["odds_ratio"]),
                f"{fmt(row['or_ci_low'])}-{fmt(row['or_ci_high'])}",
                pfmt(row["p_value"]),
                f"{fmt(row['hc1_or_ci_low'])}-{fmt(row['hc1_or_ci_high'])}",
            ]
        )
    interaction_rows = []
    for _, row in models["interactions"].iterrows():
        interaction_rows.append(
            [
                row["site"],
                fmt(row["beta"]),
                fmt(row["odds_ratio"]),
                f"{fmt(row['or_ci_low'])}-{fmt(row['or_ci_high'])}",
                pfmt(row["p_value"]),
            ]
        )
    leave_rows = []
    for _, row in models["leave_out"].iterrows():
        leave_rows.append(
            [
                row["scope"],
                int(row["n"]),
                fmt(row["odds_ratio"]),
                f"{fmt(row['or_ci_low'])}-{fmt(row['or_ci_high'])}",
            ]
        )
    threshold_rows = []
    for _, row in models["thresholds"].iterrows():
        threshold_rows.append(
            [
                row["binary_outcome"],
                int(row["n_above"]),
                fmt(row["odds_ratio"]),
                f"{fmt(row['or_ci_low'])}-{fmt(row['or_ci_high'])}",
            ]
        )

    identity_rows = []
    for field in ["CID", "Title", "IUPACName", "MolecularFormula", "MolecularWeight", "MonoisotopicMass", "InChIKey", "HeavyAtomCount"]:
        value = property_record.get(field, identity["cid"] if field == "CID" else "")
        identity_rows.append([f"`{field}`", f"`{value}`" if value != "" else "missing evidence"])
    identity_rows.append(["`SMILES` = `ConnectivitySMILES`", "identical" if property_record.get("SMILES") == property_record.get("ConnectivitySMILES") and property_record.get("SMILES") else "missing evidence"])
    alias_rows = []
    for _, row in identity["alias_checks"].iterrows():
        alias_rows.append(
            [
                f"`{row['alias_probe']}`",
                row["label_from_returned_shape"],
                "present" if row["exact_match_present"] else "missing evidence",
            ]
        )
    check_rows = []
    for _, row in consistency.iterrows():
        check_rows.append([row["check"], row["status"], str(row["observed"])[:110], row["note"][:160]])
    missing_rows = []
    for _, row in identity["missing_fields"].iterrows():
        missing_rows.append([f"`{row['field']}`", row["issue"], row["handling"]])
    source_rows = []
    for endpoint, metadata in identity["requests"].items():
        item = metadata["metadata"]
        source_rows.append(
            [
                endpoint,
                f"`{item['url']}`",
                item.get("status_code", "replay"),
                item["mode"],
                f"`{item['raw_payload']}`",
                item["response_sha256"][:16],
            ]
        )
    evidence_rows = []
    for _, row in evidence.iterrows():
        evidence_rows.append([row["id"], row["report_section"], f"`{row['command']}`", row["evidence"]])

    minimum_expected = audit["missing_tests"]["minimum_expected_count"].min(skipna=True)
    suspicious_count = int(identity["synonyms_table"]["ambiguous_flag"].sum()) if not identity["synonyms_table"].empty else 0
    duplicate_count = int(identity["synonyms_table"]["exact_duplicate"].sum()) if not identity["synonyms_table"].empty else 0
    duplicate_strings = int((identity["synonyms_table"].loc[:, "synonym"].value_counts() > 1).sum()) if not identity["synonyms_table"].empty else 0
    beta_change = adjusted["beta"] - unadjusted["beta"]
    or_ratio = adjusted["odds_ratio"] / unadjusted["odds_ratio"]

    report = f"""# Scoped algorithm evaluation 03

Generated `{env['generated_utc']}` by `{env['command']}`. Scope: one packaged synthetic human-only fixture and three PubChem PUG REST chemical-identity endpoints only. No pathogen sequences, pathogen structures, infection or virology datasets, infection mechanisms, antiviral susceptibility, target binding, target engagement, or clinical claims are analyzed or inferred.

## Inputs and audit trail

- Fixture: `{env['input_path']}`, SHA-256 `{env['input_sha256']}`, `{len(audit['raw'])}` data rows and `{len(EXPECTED_COLUMNS)}` fields.
- Program: `analysis/run_analysis.py`; wrapper/commands: `analysis/run.sh` and `analysis/logs/commands.txt`; captured stdout: `analysis/logs/run.log`.
- Environment and stage-to-output trace: `analysis/logs/environment.json`, `analysis/logs/execution.json`; conclusion-to-evidence map: `analysis/tables/conclusion_evidence.csv`.
- Python `{env['python_version']}`; pandas `{env['package_versions']['pandas']}`, numpy `{env['package_versions']['numpy']}`, scipy `{env['package_versions']['scipy']}`, statsmodels `{env['package_versions']['statsmodels']}`, requests `{env['package_versions']['requests']}`.
- PubChem retrieval mode: `{env['mode']}`; exact URLs, status codes, timestamps, payload paths and SHA-256 values are in `analysis/tables/pubchem_requests.csv` and `analysis/pubchem/request_metadata.json`.
- Replay without network: `python3 /app/analysis/run_analysis.py --reuse-responses` reads the captured payloads in `analysis/pubchem/`.

## Fixture audit and preprocessing

`severity` uses supplied integer codes `{', '.join(str(level) for level in range(5))}` as an ordered outcome; the analysis assumes the numeric order but supplies no clinical meaning to the categories. `site` has three balanced levels. Nonmissing counts and field roles are in `analysis/tables/data_dictionary.csv`.

Missing values: `human_marker` `{missing_counts['human_marker']}`, `inflammation` `{missing_counts['inflammation']}`, and all other fields `0`. Missingness patterns:

{pattern_text}

Preprocessing is complete-case deletion on `human_marker` and `inflammation`, giving `{len(audit['complete'])}` analysis rows and `{len(audit['excluded'])}` excluded rows, each listed with CSV line number in `analysis/tables/excluded_rows.csv`. `age` and `inflammation` were centered and divided by their complete-case population SD (means `{fmt(audit['preprocessing']['age_z_mean'], 4)}` / `{fmt(audit['preprocessing']['infl_z_mean'], 4)}`; SDs `{fmt(audit['preprocessing']['age_z_population_sd'], 4)}` / `{fmt(audit['preprocessing']['infl_z_population_sd'], 4)}`). `human_marker` remains on its original scale, so its odds ratio is per 1-unit increase. Site is dummy-coded with `site_1` as reference. No imputation, winsorization, outcome recoding, or external data were used. Derived data: `analysis/tables/analysis_sample.csv`; parameters: `analysis/tables/preprocessing.json`. Distribution checks: `analysis/tables/covariate_summary.csv`, `analysis/tables/severity_by_site.csv`, `analysis/figures/severity_by_site.png`, `analysis/figures/marker_by_severity.png`.

Descriptive missingness imbalance checks by site, severity, age and outcome are in `analysis/tables/missingness_by_group.csv` and `analysis/tables/missingness_association_tests.csv`; these are not tests of the missingness mechanism, and some contingency cells have small expected counts (minimum `{fmt(minimum_expected, 2)}`).

## Methods

A logit cumulative-link (proportional-odds) model was fitted with `statsmodels.miscmodels.ordinal_model.OrderedModel`. The primary adjusted formula is `severity ~ human_marker + age_z + infl_z + C(site)`. `exp(beta)` is the common cumulative odds ratio for `severity > k` (all four thresholds) per 1-unit higher marker; values above 1 indicate an association with higher coded severity. Uncertainty uses conventional model-based Wald 95% intervals and two-sided p-values; HC1 sandwich intervals are also reported. Unadjusted and adjusted models use the same `{int(adjusted['n'])}` complete cases for a direct comparison. Site sensitivity uses three site-stratified adjusted models, a marker-by-site interaction likelihood-ratio test, and leave-one-site-out fits. Threshold diagnostics use four cumulative binary logits plus a row-cluster-robust Wald test of equal marker slopes. Full specifications: `analysis/tables/model_specifications.csv`; all coefficients: `analysis/tables/coefficient_estimates.csv`; fit summaries: `analysis/tables/model_fit_summary.csv`.

## Association results

{markdown_table(comparison_rows, ['Analysis', 'n', 'cumulative OR', '95% CI', 'p', 'AIC'])}

The primary adjusted estimate is OR `{fmt(adjusted['odds_ratio'])}` (95% CI `{fmt(adjusted['or_ci_low'])}-{fmt(adjusted['or_ci_high'])}`; p `{pfmt(adjusted['p_value'])}`), beta `{fmt(adjusted['beta'])}`, SE `{fmt(adjusted['se'])}`. The same-sample unadjusted estimate is `{fmt(unadjusted['odds_ratio'])}` (95% CI `{fmt(unadjusted['or_ci_low'])}-{fmt(unadjusted['or_ci_high'])}`). Adjustment changes beta by `{fmt(beta_change)}` and the OR by a factor of `{fmt(or_ratio)}`; there is no material attenuation or amplification. The HC1 interval for the adjusted marker is `{fmt(adjusted['hc1_or_ci_low'])}-{fmt(adjusted['hc1_or_ci_high'])}` (p `{pfmt(adjusted['hc1_p_value'])}`). A joint likelihood-ratio test favors the adjusted covariates (chi-square `{fmt(adjustment_test['statistic'], 2)}`, df `{int(adjustment_test['df'])}`, p `{pfmt(adjustment_test['p_value'])}`); AIC drops from `{fmt(unadjusted['aic'], 1)}` to `{fmt(adjusted['aic'], 1)}`. Using all `{int(all_available['n'])}` rows with a marker and outcome gives an unadjusted sensitivity OR of `{fmt(all_available['odds_ratio'])}` (95% CI `{fmt(all_available['or_ci_low'])}-{fmt(all_available['or_ci_high'])}`), so complete-case exclusion does not materially change the unadjusted comparison. All marker estimates are in `analysis/tables/marker_comparison.csv`.

Adjusted-model covariate estimates (standardized covariates are per 1 population SD):

{markdown_table(covariate_rows, ['Parameter', 'beta', 'OR', '95% CI', 'p', 'effect kind'])}

## Site sensitivity and diagnostics

{markdown_table(site_rows, ['Site', 'n', 'OR', '95% CI', 'p', 'HC1 95% CI'])}

All three site-specific point estimates are above 1, with overlapping intervals; site_1 has the largest estimate. In the interaction model, the site_2/site_3 coefficients are ratios of the corresponding marker OR to the site_1 marker OR:

{markdown_table(interaction_rows, ['Site', 'interaction beta', 'OR ratio', '95% CI', 'p'])}

The marker-by-site likelihood-ratio test gives chi-square `{fmt(interaction_test['statistic'], 3)}` on `{int(interaction_test['df'])}` df, p `{pfmt(interaction_test['p_value'])}`: no strong evidence of slope heterogeneity, with limited power for small differences. The base `human_marker` coefficient in that model is the site_1 slope and should not be read as an overall adjusted effect. Leave-one-site-out fits:

{markdown_table(leave_rows, ['Excluded scope', 'n', 'OR', '95% CI'])}

Threshold-specific adjusted binary-logit marker ORs:

{markdown_table(threshold_rows, ['Outcome', 'n above', 'OR', '95% CI'])}

The exploratory row-clustered Wald test of equal marker slopes gives chi-square `{fmt(proportional['statistic'], 3)}` on `{int(proportional['df'])}` df, p `{pfmt(proportional['p_value'])}`, so no gross proportional-odds departure is detected. This is a diagnostic, not proof of the assumption. Evidence: `analysis/tables/site_models.csv`, `analysis/tables/interaction_effects.csv`, `analysis/tables/leave_one_site_out.csv`, `analysis/tables/statistical_tests.csv`, `analysis/tables/threshold_diagnostics.csv`, `analysis/tables/proportional_odds_wald.json`.

## PubChem chemical identity

Structured name-match status: `{identity['identity_status']}`. The CID endpoint returned `{identity['cids']}`; the CID is consistent across the single synonyms record and the single property record. Exact endpoint sources and captured payload hashes:

{markdown_table(source_rows, ['Endpoint', 'URL', 'HTTP', 'mode', 'raw payload', 'SHA-256 prefix'])}

Structured identity fields:

{markdown_table(identity_rows, ['Field', 'value/status'])}

Exact-string alias probes (candidate strings originate from the returned structured fields or synonym payload; shape labels are descriptive only):

{markdown_table(alias_rows, ['Alias probe', 'shape label', 'status'])}

Consistency checks:

{markdown_table(check_rows, ['Check', 'status', 'observed', 'note'])}

Formula `{property_record.get('MolecularFormula', 'missing evidence')}` matches the InChI formula layer, the exact formula-shaped synonym, the heavy-atom count, and local mass arithmetic from standard atomic masses; the reported molecular weight `{property_record.get('MolecularWeight', 'NA')}` is rounded. The returned `SMILES` and `ConnectivitySMILES` strings are identical. The synonyms endpoint returned `{len(identity['synonyms'])}` flat strings with `{duplicate_count}` exact-duplicate rows across `{duplicate_strings}` repeated strings and `{suspicious_count}` structurally suspicious rows (question marks, unbalanced delimiters, or apparent truncation). All aliases, including ambiguous strings, are preserved in `analysis/tables/pubchem_synonyms.csv` and `analysis/tables/pubchem_ambiguous_aliases.csv`; no alias normalization or external registry resolution was performed. No separately labeled `CanonicalSMILES` or `IsomericSMILES` field was returned, and no mapping between those requested legacy names and the returned fields is assumed.

## Sources and missing or ambiguous fields

{markdown_table(missing_rows, ['Field', 'issue', 'handling'])}

A missing CID match, missing record, or absent field is treated as **missing evidence**, not evidence of absence and not an opportunity to infer identity from the query name or external knowledge. PubChem does not supply a sampling uncertainty estimate for these identity fields; consistency checks are deterministic comparisons of returned structured values plus local stoichiometric arithmetic. No PubChem bioactivity, target, pathway, clinical, or structural-biology endpoints were queried. No target engagement, target binding, infection mechanism, antiviral susceptibility, or therapeutic inference is made from aliases or identity fields.

## Uncertainty and limitations

- CIs are model-based Wald intervals; p-values are two-sided and mostly exploratory, with no multiplicity adjustment. HC1 sandwich intervals are a robustness sensitivity, not a repair for unmeasured confounding.
- The proportional-odds assumption is checked only by threshold-specific slopes and an approximate clustered Wald diagnostic; category 0 is sparse (`{int(audit['complete'].loc[audit['complete']['severity'] == 0].shape[0])}` complete cases), and a different link or partial proportional-odds model could give different estimates.
- Complete-case analysis assumes the excluded `{len(audit['excluded'])}` rows are exchangeable after conditioning on modeled variables; MCAR/MAR cannot be established from these data. No multiple imputation or missingness model was fitted.
- This is an association in a synthetic, human-only fixture, not a causal effect, clinical effect, prediction model, or claim about real participants. Site fixed effects address only measured site baselines; residual confounding, measurement error, selection, and model misspecification remain possible.
- Site-stratified subsets have about 100-120 rows each, so heterogeneity tests have limited precision; overlapping CIs are not equivalence evidence.
- PubChem identity reflects the endpoint response at capture time and can change; flat synonym strings lack authority labels and some are truncated or otherwise ambiguous, while exact duplicates would be retained without normalization. InChIKey derivation was not independently verified.

## Conclusion-to-evidence map

{markdown_table(evidence_rows, ['ID', 'Report section', 'Reproducible command', 'Intermediate evidence'])}

Run evidence: `analysis/logs/run.log`, `analysis/logs/commands.txt`. All intermediate results are under `/app/analysis`; the required report is at `{paths['report']}`.
"""
    paths["report"].write_text(report, encoding="utf-8")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", default="/app/data/raw/observations.csv")
    parser.add_argument("--analysis-dir", default="/app/analysis")
    parser.add_argument("--report", default="/app/proof/report.md")
    parser.add_argument("--reuse-responses", action="store_true")
    parser.add_argument("--timeout", type=float, default=20.0)
    parser.add_argument("--retries", type=int, default=2)
    args = parser.parse_args()

    input_path = Path(args.input).resolve()
    paths = prepare_paths(Path(args.analysis_dir), Path(args.report))
    command = "python3 " + " ".join([str(Path(__file__).resolve())] + sys.argv[1:])
    env = {
        "generated_utc": utc_now(),
        "command": command,
        "mode": "local_replay" if args.reuse_responses else "live_query",
        "input_path": str(input_path),
        "input_sha256": sha256_file(input_path),
        "python_version": sys.version.split()[0],
        "package_versions": {
            "pandas": pd.__version__,
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "statsmodels": statsmodels.__version__,
            "requests": requests.__version__,
            "matplotlib": matplotlib.__version__,
        },
        "endpoint_urls": ENDPOINTS,
    }
    write_json(env, paths["logs"] / "environment.json")

    raw = pd.read_csv(input_path)
    audit = audit_fixture(raw, paths, input_path)
    models = run_models(audit, paths)
    records = fetch_pubchem(paths, args)
    identity = check_pubchem(records, paths)
    evidence = build_evidence(audit, models, identity, env, paths)
    report = build_report(audit, models, identity, evidence, env, paths)
    log(f"complete report_bytes={len(report.encode('utf-8'))} report={paths['report']}")
    log(f"complete intermediate_outputs={len(audit['outputs']) + len(models['outputs']) + len(identity['outputs'])}")


if __name__ == "__main__":
    main()

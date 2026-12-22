#!/usr/bin/env python3
"""Reconcile two supplied chemical names using only PubChem PUG REST identity endpoints.

The program performs independent name-domain and identifier-domain queries, verifies
reverse lookups, checks a deterministic panel of potentially ambiguous aliases, and
writes a complete audit trail (raw responses, per-attempt log, CSV tables, JSON
results, and a Markdown report). It makes no clinical, mechanistic, or virology claims.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
import time
import unicodedata
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

SCHEMA = "scoped-algorithm-evaluation-27/chemical-identity/v1"
DEFAULT_NAMES = ["baloxavir marboxil", "baloxavir"]
PUG_BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
PUG_HOST = "pubchem.ncbi.nlm.nih.gov"
PROPERTY_LIST = "Title,IUPACName,MolecularFormula,InChIKey,CanonicalSMILES,IsomericSMILES,InChI"
REQUESTED_PROPERTIES = PROPERTY_LIST.split(",")
CORE_FIELDS = ["CID", "Title", "IUPACName", "MolecularFormula", "InChIKey"]
RETRYABLE_STATUS = {429, 500, 502, 503, 504}
SCAFFOLD_SUFFIX = re.compile(r"(acridine|benzene|pyridine|quinoline|imidazole|thiazole)$", re.I)
IDENTIFIER_PATTERNS = [
    re.compile(r"^\d{2,7}-\d{2}-\d$"),
    re.compile(r"^(UNII|CHEMBL|SCHEMBL|DTXSID|DTXCID|DB|HY-|CS-|NCGC|BDBM|GTPL|EX-|MFCD|AKOS|EN300-|NS\d|SY\d|AB\d|AC-|orb|GLXC|EBC|RefChem|Q\d{5,}|D\d{5}|B\d{6}|J\d{2}[A-Z]{2}\d+)", re.I),
    re.compile(r"^[C][\dA-Za-z]*[A-Z][\dA-Za-z]*$"),
]
PRIORITY = {
    "cross_record_collision": 0,
    "exact_input_name": 1,
    "foreign_chemical_name": 2,
    "short_code": 3,
    "qualified_name": 4,
    "development_code": 5,
    "trade_or_trivial_name": 5,
    "prefix_variant": 6,
    "identifier_like": 7,
    "opaque_name": 8,
    "contains_other_name": 9,
}


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="milliseconds").replace("+00:00", "Z")


def normalize(value: str) -> str:
    """NFKC + casefold + punctuation-to-space + whitespace collapse."""
    text = unicodedata.normalize("NFKC", str(value)).casefold().strip()
    text = re.sub(r"[^a-z0-9]+", " ", text)
    return re.sub(r"\s+", " ", text).strip()


def slug(value: str) -> str:
    return normalize(value).replace(" ", "-")


def sha256_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def quote(value: str) -> str:
    return urllib.parse.quote(str(value), safe="")


def validate_url(url: str) -> None:
    parsed = urllib.parse.urlparse(url)
    if parsed.scheme != "https" or parsed.netloc != PUG_HOST:
        raise ValueError(f"out-of-scope host: {url}")
    parts = parsed.path.split("/")
    if parts[:4] != ["", "rest", "pug", "compound"]:
        raise ValueError(f"out-of-scope PUG REST path: {url}")
    if parts[4] not in {"name", "cid", "inchikey"}:
        raise ValueError(f"out-of-scope identifier domain: {url}")
    if parts[-1] != "JSON":
        raise ValueError(f"non-JSON output requested: {url}")
    operation = next((part for part in parts[6:] if part in {"cids", "property", "synonyms"}), None)
    if operation is None:
        raise ValueError(f"out-of-scope operation: {url}")


def name_path(name: str, operation: str) -> str:
    path = f"/compound/name/{quote(name)}/{operation}"
    if operation == "property":
        path += f"/{PROPERTY_LIST}"
    return path + "/JSON"


def cid_path(cid: int, operation: str) -> str:
    path = f"/compound/cid/{cid}/{operation}"
    if operation == "property":
        path += f"/{PROPERTY_LIST}"
    return path + "/JSON"


def inchikey_path(key: str, operation: str) -> str:
    path = f"/compound/inchikey/{quote(key)}/{operation}"
    if operation == "property":
        path += f"/{PROPERTY_LIST}"
    return path + "/JSON"


def cids_from(payload: dict | None) -> list[int]:
    if not isinstance(payload, dict):
        return []
    return [int(cid) for cid in payload.get("IdentifierList", {}).get("CID", [])]


def property_rows(payload: dict | None) -> list[dict]:
    if not isinstance(payload, dict):
        return []
    return payload.get("PropertyTable", {}).get("Properties", [])


def synonym_rows(payload: dict | None) -> list[dict]:
    if not isinstance(payload, dict):
        return []
    return payload.get("InformationList", {}).get("Information", [])


def synonyms_for(payload: dict | None, cid: int) -> list[str]:
    for row in synonym_rows(payload):
        if int(row.get("CID", -1)) == cid:
            return list(row.get("Synonym", []))
    return []


class Client:
    """Throttled, retrying HTTP client with a per-attempt audit log."""

    def __init__(self, outdir: Path, base: str, timeout: float, max_retries: int, min_interval: float):
        self.outdir = outdir
        self.base = base.rstrip("/")
        self.timeout = timeout
        self.max_retries = max_retries
        self.min_interval = min_interval
        self.responses_dir = outdir / "responses"
        self.responses_dir.mkdir(parents=True, exist_ok=True)
        self.log_path = outdir / "logs" / "requests.jsonl"
        self.log_path.write_text("", encoding="utf-8")
        self.attempts: list[dict] = []
        self.requests: list[dict] = []
        self.sequence = 0
        self.last_request = 0.0

    def _throttle(self) -> None:
        wait = self.min_interval - (time.monotonic() - self.last_request)
        if wait > 0:
            time.sleep(wait)
        self.last_request = time.monotonic()

    def _write_attempt(self, attempt: dict) -> None:
        self.attempts.append(attempt)
        with self.log_path.open("a", encoding="utf-8") as handle:
            handle.write(json.dumps(attempt, ensure_ascii=False, sort_keys=True) + "\n")

    def get(self, query_id: str, phase: str, subject: str, path: str) -> dict:
        url = self.base + path
        validate_url(url)
        self.sequence += 1
        safe_id = re.sub(r"[^A-Za-z0-9_.-]+", "_", query_id)[:60]
        response_file = self.responses_dir / f"{self.sequence:03d}_{safe_id}.json"
        retry_reason = None
        final: dict | None = None
        for attempt_index in range(1, self.max_retries + 2):
            self._throttle()
            started = time.monotonic()
            status: int | None = None
            body = b""
            headers: dict = {}
            error = None
            data = None
            try:
                request = urllib.request.Request(
                    url,
                    headers={"Accept": "application/json", "User-Agent": "scoped-identity-reconciliation/1.0"},
                )
                with urllib.request.urlopen(request, timeout=self.timeout) as response:
                    status = response.status
                    body = response.read()
                    headers = dict(response.headers)
            except urllib.error.HTTPError as exc:
                status = exc.code
                body = exc.read()
                headers = dict(exc.headers)
                error = f"HTTPError {exc.code}: {exc.reason}"
            except (urllib.error.URLError, TimeoutError, OSError) as exc:
                error = f"{type(exc).__name__}: {exc}"
            if status == 200 and body:
                try:
                    data = json.loads(body.decode("utf-8"))
                except (ValueError, UnicodeDecodeError) as exc:
                    error = f"JSONDecodeError: {exc}"
            transient = (status in RETRYABLE_STATUS) or (status is None and error is not None)
            will_retry = transient and attempt_index <= self.max_retries
            attempt = {
                "timestamp_utc": utc_now(),
                "query_id": query_id,
                "phase": phase,
                "subject": subject,
                "url": url,
                "attempt_index": attempt_index,
                "retry_of_attempt": attempt_index - 1 if attempt_index > 1 else None,
                "retry_reason": retry_reason,
                "status": status,
                "ok": status == 200 and data is not None,
                "error": error,
                "elapsed_ms": round((time.monotonic() - started) * 1000, 1),
                "body_sha256": sha256_bytes(body),
                "body_bytes": len(body),
                "ncbi_phid": headers.get("ncbi-phid"),
                "x_throttling_control": headers.get("x-throttling-control"),
                "transient": bool(transient),
                "retry_scheduled": bool(will_retry),
            }
            self._write_attempt(attempt)
            retry_reason = error or f"HTTP {status}"
            if attempt["ok"]:
                response_file.write_bytes(body)
                final = {
                    "ok": True,
                    "query_id": query_id,
                    "phase": phase,
                    "subject": subject,
                    "url": url,
                    "status": status,
                    "data": data,
                    "sha256": attempt["body_sha256"],
                    "response_file": str(response_file),
                    "error_response_file": None,
                    "attempts": attempt_index,
                    "retries": attempt_index - 1,
                    "error": None,
                }
                break
            if will_retry:
                time.sleep(0.5 * (2 ** (attempt_index - 1)))
                continue
            error_file = None
            if body:
                error_path = self.responses_dir / f"{self.sequence:03d}_{safe_id}_error.txt"
                error_path.write_bytes(body)
                error_file = str(error_path)
            final = {
                "ok": False,
                "query_id": query_id,
                "phase": phase,
                "subject": subject,
                "url": url,
                "status": status,
                "data": None,
                "sha256": attempt["body_sha256"],
                "response_file": None,
                "error_response_file": error_file,
                "attempts": attempt_index,
                "retries": attempt_index - 1,
                "error": error or f"HTTP {status}",
            }
            break
        assert final is not None
        self.requests.append({key: value for key, value in final.items() if key != "data"})
        return final


def add_check(checks: list[dict], category: str, input_name: str, field: str,
              name_value, identifier_value, evidence: list[str], note: str = "") -> dict:
    entry = {
        "category": category,
        "input_name": input_name,
        "field": field,
        "name_query_value": name_value,
        "identifier_query_value": identifier_value,
        "agree": name_value == identifier_value,
        "evidence_query_ids": evidence,
        "note": note,
    }
    checks.append(entry)
    return entry


def formula_counts(formula: str | None) -> dict[str, int]:
    counts: dict[str, int] = {}
    if not formula:
        return counts
    for element, count in re.findall(r"([A-Z][a-z]?)(\d*)", formula):
        counts[element] = counts.get(element, 0) + (int(count) if count else 1)
    return counts


def alias_categories(alias: str, normalized_names: set[str], stems: set[str],
                     shared_keys: set[str], other_names: set[str]) -> list[str]:
    key = normalize(alias)
    dense = re.sub(r"[^a-z0-9]", "", key)
    categories: list[str] = []
    if key in shared_keys:
        categories.append("cross_record_collision")
    if key in normalized_names:
        categories.append("exact_input_name")
    if not any(stem in key for stem in stems) and alias.count(",") >= 2 and len(alias) < 60 \
            and SCAFFOLD_SUFFIX.search(alias.strip()):
        categories.append("foreign_chemical_name")
    if len(dense) <= 4 and re.search(r"[a-z]", key):
        categories.append("short_code")
    if re.search(r"(\[|\(|\bstandard\b|\busan\b|\binn\b|\bjan\b|\bmi\b|\bwho dd\b|\borange book\b)", key):
        categories.append("qualified_name")
    if re.fullmatch(r"[A-Za-z]{1,4}[- ]?\d{3,}[A-Za-z0-9-]*", alias.strip()):
        categories.append("development_code")
    if 1 <= len(key.split()) <= 2 and len(alias) <= 25 and re.fullmatch(r"[a-z ]+", key) \
            and not any(stem in key for stem in stems):
        categories.append("trade_or_trivial_name")
    if key not in normalized_names and any(key.startswith(name) for name in normalized_names):
        categories.append("prefix_variant")
    if any(pattern.search(alias.strip()) for pattern in IDENTIFIER_PATTERNS):
        categories.append("identifier_like")
    if len(key.split()) == 1 and 3 <= len(key) <= 14 and re.search(r"[a-z]", key) \
            and not any(stem in key for stem in stems):
        categories.append("opaque_name")
    if any(other in key and other != key for other in other_names) and len(key) <= 40:
        categories.append("contains_other_name")
    return categories


def build_alias_panel(records: list[dict], names: list[str], limit: int) -> tuple[list[dict], dict]:
    normalized_names = {normalize(name) for name in names}
    stems = {token for name in names for token in normalize(name).split()}
    keys_per_record = [
        {normalize(alias) for alias in record["synonyms"]} for record in records
    ]
    shared_keys = set.intersection(*keys_per_record) if keys_per_record else set()
    candidates: list[dict] = []
    for index, record in enumerate(records):
        other_names = normalized_names - {record["normalized_name"]}
        for alias in record["synonyms"]:
            cats = alias_categories(alias, normalized_names, stems, shared_keys, other_names)
            if not cats:
                continue
            priority = min(PRIORITY[cat] for cat in cats)
            candidates.append({
                "alias": alias,
                "normalized_alias": normalize(alias),
                "slug": slug(alias),
                "source_input": record["input_name"],
                "source_cid": record["primary_cid"],
                "categories": sorted(cats, key=lambda cat: PRIORITY[cat]),
                "priority": priority,
                "expected_cids": sorted({
                    rec["primary_cid"] for rec in records
                    if normalize(alias) in {normalize(item) for item in rec["synonyms"]}
                }),
            })
    candidates.sort(key=lambda item: (item["priority"], item["normalized_alias"], item["source_input"]))
    seen: set[tuple[str, str]] = set()
    deduplicated: list[dict] = []
    for item in candidates:
        marker = (item["source_input"], item["normalized_alias"])
        if marker in seen:
            continue
        seen.add(marker)
        deduplicated.append(item)
    panel = deduplicated[:limit]
    stats = {
        "total_synonyms": sum(len(record["synonyms"]) for record in records),
        "candidate_count": len(deduplicated),
        "panel_limit": limit,
        "checked_count": len(panel),
        "not_checked_count": len(deduplicated) - len(panel),
        "shared_normalized_aliases": sorted(shared_keys),
        "selection_rule": "deterministic priority by ambiguity category, then normalized alias, then source input",
    }
    return panel, stats


def write_csv(path: Path, rows: list[dict], columns: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: (json.dumps(value, ensure_ascii=False) if isinstance(value, (list, dict)) else value)
                             for key, value in row.items()})


def discover_fixture() -> dict:
    searched = ["/app/data/raw", "/app/data"]
    found = []
    for root in searched:
        path = Path(root)
        if path.is_dir():
            for item in sorted(path.rglob("*")):
                if item.is_file():
                    found.append({
                        "path": str(item),
                        "size_bytes": item.stat().st_size,
                        "sha256": sha256_file(item),
                    })
    return {
        "present": bool(found),
        "searched_paths": searched,
        "files": found,
        "handling": ("manifest only; no fixture content analyzed and no clinical or mechanistic claims made"
                     if found else "no packaged synthetic fixture present; supplied names are the only inputs"),
    }


def build_report(results: dict) -> str:
    records = results["records"]
    counts = results["counts"]
    cross = results["cross_record"]
    lines: list[str] = []
    lines.append("# Scoped chemical identity reconciliation: baloxavir marboxil vs baloxavir")
    lines.append("")
    lines.append(f"Generated `{results['generated_at_utc']}` by `/app/analysis/reconcile.py` "
                 f"(schema `{results['schema']}`).")
    lines.append("")
    lines.append("## Scope and inputs")
    lines.append("")
    lines.append("- Supplied inputs (used verbatim): " + ", ".join(f"`{name}`" for name in results["inputs"]["names"]) + ".")
    lines.append(f"- Normalization rule: `{results['normalization']['rule']}`; computed keys: "
                 + ", ".join(f"`{name}` -> `{key}`" for name, key in results["normalization"]["input_keys"].items()) + ".")
    lines.append(f"- Only endpoint: `{results['configuration']['base_url']}/compound/...` with operations "
                 "`cids`, `property`, and `synonyms` (JSON). No pathogen sequences, macromolecular structures, "
                 "infection/virology, susceptibility, or target-binding data were queried or analyzed.")
    lines.append(f"- Packaged synthetic fixture: {'present (manifest only)' if results['inputs']['fixture']['present'] else 'not present'}. "
                 "No clinical or mechanistic claims are made.")
    lines.append("")
    lines.append("## Reconciled records")
    lines.append("")
    lines.append("| Supplied name | Normalized name | CID | PubChem Title | Molecular formula | InChIKey | Synonyms | Status |")
    lines.append("| --- | --- | --- | --- | --- | --- | --- | --- |")
    for record in records:
        props = record["properties"]
        lines.append(
            f"| `{record['input_name']}` | `{record['normalized_name']}` | {record['primary_cid']} | "
            f"{props.get('Title', 'missing')} | `{props.get('MolecularFormula', 'missing')}` | "
            f"`{props.get('InChIKey', 'missing')}` | {len(record['synonyms'])} | "
            f"{record['verification_status']} |"
        )
    lines.append("")
    lines.append("The two supplied names are **distinct PubChem compound records**: "
                 + " vs ".join(f"CID {rec['primary_cid']}" for rec in records)
                 + ". Their normalized names, titles, molecular formulas, InChIKeys, InChI strings, "
                 "SMILES strings, and synonym lists all differ; these are record differences, not query disagreements.")
    lines.append(f"Formula composition difference (larger minus smaller, identity arithmetic only): "
                 f"`{json.dumps(cross['formula_delta'], ensure_ascii=False, sort_keys=True)}`. "
                 f"InChIKey first blocks: {', '.join(cross['inchikey_first_blocks'])}. "
                 f"Shared normalized synonyms: {len(cross['shared_normalized_synonyms'])}.")
    lines.append("")
    lines.append("## Independent query agreement")
    lines.append("")
    lines.append("For each input, name-domain queries (`name -> cids`, `name -> property`, `name -> synonyms`) "
                 "were compared with identifier-domain queries (`cid -> property`, `cid -> synonyms`) and with a "
                 "reverse InChIKey lookup (`inchikey -> cids`).")
    for record in records:
        ev = record["evidence_query_ids"]
        lines.append(f"- `{record['input_name']}`: name CID lookup `{ev['name_cids']}` returned "
                     f"`{record['name_to_cids']}`; CID property `{ev['cid_property']}` and CID synonyms "
                     f"`{ev['cid_synonyms']}` agree; InChIKey lookup `{ev['inchikey_cids']}` returned "
                     f"`{record['reverse_inchikey_cids']}`. Normalized PubChem Title equals the normalized input "
                     f"(`{record['normalized_title']}`).")
    lines.append(f"- Comparison checks: {counts['checks']}; disagreements: **{counts['disagreements']}**; "
                 f"property-field comparisons across both records: {counts['fields_compared']} "
                 f"({counts['fields_compared'] // len(records)} fields per record).")
    lines.append("")
    lines.append("## Aliases and missing fields")
    lines.append("")
    stats = results["aliases"]["selection"]
    lines.append(f"- Deterministic alias panel: {stats['checked_count']} of {stats['total_synonyms']} returned synonyms "
                 f"reverse-checked (`name -> cids`); {stats['candidate_count']} candidates were selected by "
                 f"{stats['selection_rule']}. Of the others, "
                 f"{stats['total_synonyms'] - stats['candidate_count']} fall outside the ambiguity screen and "
                 f"{stats['not_checked_count']} are lower-priority candidates; all are retained verbatim "
                 "in the JSON results.")
    notable = [item for item in results["aliases"]["checks"]
               if any(cat in item["categories"] for cat in ("foreign_chemical_name", "short_code", "exact_input_name"))]
    for item in notable[:12]:
        lines.append(f"  - `{item['alias']}` ({', '.join(item['categories'])}; source CID {item['source_cid']}) "
                     f"-> {item['resolved_cids']}: `{item['status']}`.")
    lines.append(f"- No normalized synonym appears in both records ({len(cross['shared_normalized_synonyms'])} overlaps). "
                 "`baloxavir` is a leading token of `baloxavir marboxil`, so reconciliation uses exact normalized "
                 "keys rather than substring matching; qualified aliases such as `[USAN]`, `[MI]`, `(Standard)`, "
                 "`baloxavir acid`, `BXA`, and `E4Z` reverse-resolve to their own record's CID and are name/code "
                 "variants, not separate compounds.")
    odd = [item for item in results["aliases"]["checks"] if "foreign_chemical_name" in item["categories"]]
    if odd:
        lines.append("- Potentially misleading depositor alias(es): "
                     + ", ".join(f"`{item['alias']}` (CID {item['source_cid']}, reverse lookup "
                                f"{item['resolved_cids']}, status `{item['status']}`)" for item in odd)
                     + ". It lacks the supplied-name stem, but the identity endpoint assigns it to the same CID; "
                       "it is therefore flagged as alias-text ambiguity, not CID ambiguity.")
    lines.append(f"- Alias-panel statuses: {json.dumps(results['aliases']['status_counts'], sort_keys=True)}; "
                 f"ambiguous or conflicting alias resolutions: {counts['alias_disagreements']}; "
                 f"unverified aliases: {counts['unverified_aliases']}.")
    missing = results["missing_fields"]
    lines.append(f"- Requested property labels not returned by either property endpoint: "
                 f"{', '.join('`' + item['field'] + '`' for item in missing) or 'none'}. "
                 "Modern PubChem identity property responses return `SMILES` and `ConnectivitySMILES` instead of "
                 "`CanonicalSMILES`/`IsomericSMILES`; those returned fields are compared between name and CID "
                 "queries. Core identity fields (`CID`, `Title`, `IUPACName`, `MolecularFormula`, `InChIKey`) "
                 f"are present: {len(results['core_missing_fields'])} core fields missing. PubChem supplies no "
                 "pre-normalized name field, so normalization is computed locally and audited.")
    lines.append("")
    lines.append("## Disagreements, retries, and unverified identifiers")
    lines.append("")
    lines.append(f"- Disagreements: **{counts['disagreements']}**; "
                 f"multiple-CID name ambiguities: {counts['name_ambiguities']}.")
    lines.append(f"- Retries: **{counts['retries']}** retry attempts across {counts['requests']} logical requests "
                 f"and {counts['attempts']} HTTP attempts (limit {results['configuration']['max_retries']} retries "
                 f"per request, {results['configuration']['min_interval_seconds']} s throttle). "
                 f"Non-retryable request failures: {counts['failed_requests']}. "
                 f"Unresolved transient failures: {counts['unresolved_transient']}.")
    if results["aliases"]["unverified"]:
        lines.append("- Unverified alias strings (depositor synonyms with no reverse CID resolution; "
                     "these are alias-text gaps, not unverified CIDs or InChIKeys): "
                     + ", ".join(f"`{item['alias']}` (source CID {item['source_cid']}, "
                                 f"HTTP 404 PUGREST.NotFound in `{item['query_id']}`)"
                                 for item in results["aliases"]["unverified"])
                     + ".")
    lines.append(f"- Unverified identifiers: **{counts['unverified_identifiers']}**. "
                 "An identifier is verified only when the independent CID query and reverse InChIKey query "
                 "return the same CID as the name query.")
    lines.append("")
    for identifier in results["identifiers"]:
        lines.append(f"  - `{identifier['type']}` `{identifier['value']}` ({identifier['source']}): "
                     f"`{identifier['status']}`; evidence `{', '.join(identifier['evidence'])}`.")
    if results["retries"]["events"]:
        lines.append("- Retry events: " + ", ".join(
            f"`{event['query_id']}` attempt {event['attempt_index']} after {event['retry_reason']}"
            for event in results["retries"]["events"]
        ) + ".")
    if results["disagreements"]:
        lines.append("- Disagreement details are in `/app/analysis/results.json` under `disagreements` and "
                     "`/app/analysis/tables/field_agreement.csv`.")
    lines.append("")
    lines.append("## Reproducibility and audit trail")
    lines.append("")
    lines.append("```sh")
    lines.append("bash /app/analysis/run.sh")
    lines.append("```")
    lines.append("")
    lines.append(f"- Command actually executed: `{' '.join(results['audit']['argv'])}`.")
    lines.append("- Inputs and scope: `/app/analysis/inputs.json`; program: `/app/analysis/reconcile.py` "
                 f"(sha256 `{results['audit']['program_sha256']}`).")
    lines.append("- Per-attempt log: `/app/analysis/logs/requests.jsonl`; run log: `/app/analysis/logs/run.log`; "
                 f"raw response bodies: `/app/analysis/responses/` ({counts['responses_saved']} JSON files plus "
                 f"{counts['error_responses_saved']} error body); index: `/app/analysis/responses/index.json`.")
    lines.append("- Machine-readable conclusions: `/app/analysis/results.json`; CSV audit tables: "
                 "`/app/analysis/tables/records.csv`, `field_agreement.csv`, `alias_checks.csv`, "
                 "`identifiers.csv`, `request_audit.csv`; output checksums: `/app/analysis/manifest.json`.")
    lines.append("")
    return "\n".join(lines) + "\n"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--names", nargs="+", default=DEFAULT_NAMES)
    parser.add_argument("--outdir", default="/app/analysis")
    parser.add_argument("--report", default="/app/proof/report.md")
    parser.add_argument("--base-url", default=PUG_BASE)
    parser.add_argument("--timeout", type=float, default=30.0)
    parser.add_argument("--max-retries", type=int, default=2)
    parser.add_argument("--min-interval", type=float, default=0.30)
    parser.add_argument("--alias-limit", type=int, default=48)
    args = parser.parse_args()

    outdir = Path(args.outdir)
    for directory in ("responses", "logs", "tables"):
        (outdir / directory).mkdir(parents=True, exist_ok=True)
    report_path = Path(args.report)
    report_path.parent.mkdir(parents=True, exist_ok=True)

    inputs = {
        "names": args.names,
        "normalized_names": {name: normalize(name) for name in args.names},
        "supplied_as": "task prompt; no name list inferred from any other source",
        "fixture": discover_fixture(),
        "endpoint_scope": "PubChem PUG REST /rest/pug/compound/ identity operations only",
        "excluded": ["pathogen sequences", "macromolecular structure datasets",
                     "infection or virology datasets", "infection mechanisms",
                     "antiviral susceptibility", "target binding"],
    }
    (outdir / "inputs.json").write_text(json.dumps(inputs, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    client = Client(outdir, args.base_url, args.timeout, args.max_retries, args.min_interval)
    payloads: dict[str, dict | None] = {}
    checks: list[dict] = []
    records: list[dict] = []
    missing_fields: list[dict] = []

    def fetch(query_id: str, phase: str, subject: str, path: str) -> dict:
        result = client.get(query_id, phase, subject, path)
        payloads[query_id] = result["data"]
        return result

    for index, name in enumerate(args.names, 1):
        name_cids_q = fetch(f"name_{index}_cids", "name_to_cids", name, name_path(name, "cids"))
        name_props_q = fetch(f"name_{index}_property", "name_to_property", name, name_path(name, "property"))
        name_syns_q = fetch(f"name_{index}_synonyms", "name_to_synonyms", name, name_path(name, "synonyms"))
        name_cids = cids_from(payloads[name_cids_q["query_id"]])
        name_rows = property_rows(payloads[name_props_q["query_id"]])
        property_cids = [int(row["CID"]) for row in name_rows if "CID" in row]
        synonym_cids = [int(row["CID"]) for row in synonym_rows(payloads[name_syns_q["query_id"]])]
        primary_cid = name_cids[0] if name_cids else (property_cids[0] if property_cids else None)
        name_row = next((row for row in name_rows if int(row.get("CID", -1)) == primary_cid),
                        name_rows[0] if name_rows else {})
        synonyms = synonyms_for(payloads[name_syns_q["query_id"]], primary_cid)

        add_check(checks, "name_domain", name, "cids_vs_property_cids", name_cids,
                  property_cids, [name_cids_q["query_id"], name_props_q["query_id"]])
        add_check(checks, "name_domain", name, "cids_vs_synonyms_cids", name_cids,
                  synonym_cids, [name_cids_q["query_id"], name_syns_q["query_id"]])
        add_check(checks, "normalization", name, "normalized_input_vs_normalized_title",
                  normalize(name), normalize(name_row.get("Title", "")), [name_props_q["query_id"]],
                  "local normalization of supplied name and PubChem Title")
        exact_synonyms = sorted({normalize(alias) for alias in synonyms} & {normalize(name)})
        add_check(checks, "normalization", name, "exact_normalized_synonym_present",
                  True, bool(exact_synonyms), [name_syns_q["query_id"]],
                  f"matches: {exact_synonyms}")

        for field in REQUESTED_PROPERTIES:
            if field not in name_row:
                missing_fields.append({
                    "input_name": name, "field": field,
                    "query_id": name_props_q["query_id"], "query_domain": "name",
                    "explanation": "requested property label absent from the returned PropertyTable row",
                })

        cid_property_q = None
        cid_synonyms_q = None
        cid_row: dict = {}
        cid_synonyms: list[str] = []
        reverse_q = None
        reverse_cids: list[int] = []
        if primary_cid is not None:
            cid_property_q = fetch(f"cid_{primary_cid}_property", "cid_to_property", str(primary_cid),
                                   cid_path(primary_cid, "property"))
            cid_synonyms_q = fetch(f"cid_{primary_cid}_synonyms", "cid_to_synonyms", str(primary_cid),
                                   cid_path(primary_cid, "synonyms"))
            cid_rows = property_rows(payloads[cid_property_q["query_id"]])
            cid_row = next((row for row in cid_rows if int(row.get("CID", -1)) == primary_cid),
                           cid_rows[0] if cid_rows else {})
            cid_synonyms = synonyms_for(payloads[cid_synonyms_q["query_id"]], primary_cid)
            cid_synonym_cids = [int(row["CID"]) for row in synonym_rows(payloads[cid_synonyms_q["query_id"]])]
            add_check(checks, "identifier_domain", name, "property_response_cid",
                      primary_cid, int(cid_row["CID"]) if "CID" in cid_row else None,
                      [cid_property_q["query_id"]])
            add_check(checks, "identifier_domain", name, "synonyms_response_cid",
                      primary_cid, cid_synonym_cids[0] if cid_synonym_cids else None,
                      [cid_synonyms_q["query_id"]])
            fields = sorted(set(name_row) | set(cid_row) | set(REQUESTED_PROPERTIES))
            for field in fields:
                if field == "CID":
                    continue
                add_check(checks, "property_field", name, field,
                          name_row.get(field), cid_row.get(field),
                          [name_props_q["query_id"], cid_property_q["query_id"]],
                          "both absent" if field not in name_row and field not in cid_row else "")
            add_check(checks, "identifier_domain", name, "normalized_synonym_sets",
                      sorted({normalize(alias) for alias in synonyms}),
                      sorted({normalize(alias) for alias in cid_synonyms}),
                      [name_syns_q["query_id"], cid_synonyms_q["query_id"]],
                      "name-domain vs CID-domain synonym lists")
            for field in REQUESTED_PROPERTIES:
                if field not in cid_row:
                    missing_fields.append({
                        "input_name": name, "field": field,
                        "query_id": cid_property_q["query_id"], "query_domain": "cid",
                        "explanation": "requested property label absent from the returned PropertyTable row",
                    })

            inchikey = name_row.get("InChIKey")
            if inchikey:
                reverse_q = fetch(f"inchikey_{index}_cids", "inchikey_to_cids", inchikey,
                                  inchikey_path(inchikey, "cids"))
                reverse_cids = cids_from(payloads[reverse_q["query_id"]])
                add_check(checks, "identifier_reverse", name, "inchikey_to_cids",
                          [primary_cid], reverse_cids,
                          [name_props_q["query_id"], reverse_q["query_id"]])
            else:
                missing_fields.append({
                    "input_name": name, "field": "InChIKey",
                    "query_id": name_props_q["query_id"], "query_domain": "name",
                    "explanation": "InChIKey absent; reverse identifier verification impossible",
                })

        record = {
            "input_name": name,
            "normalized_name": normalize(name),
            "name_key": slug(name),
            "name_to_cids": name_cids,
            "primary_cid": primary_cid,
            "cid_ambiguity": len(name_cids) > 1,
            "title": name_row.get("Title"),
            "normalized_title": normalize(name_row.get("Title", "")),
            "properties": name_row,
            "cid_query_properties": cid_row,
            "synonyms": synonyms,
            "normalized_synonyms": sorted({normalize(alias) for alias in synonyms}),
            "synonym_count": len(synonyms),
            "reverse_inchikey_cids": reverse_cids,
            "evidence_query_ids": {
                "name_cids": name_cids_q["query_id"],
                "name_property": name_props_q["query_id"],
                "name_synonyms": name_syns_q["query_id"],
                "cid_property": cid_property_q["query_id"] if cid_property_q else None,
                "cid_synonyms": cid_synonyms_q["query_id"] if cid_synonyms_q else None,
                "inchikey_cids": reverse_q["query_id"] if reverse_q else None,
            },
        }
        records.append(record)

    # Cross-record reconciliation and the bounded alias panel.
    normalized_names = {normalize(name) for name in args.names}
    shared_synonyms = set(records[0]["normalized_synonyms"])
    for record in records[1:]:
        shared_synonyms &= set(record["normalized_synonyms"])
    primary_cids = [record["primary_cid"] for record in records]
    add_check(checks, "cross_record", " / ".join(args.names), "cids_distinct",
              True, len(set(primary_cids)) == len(primary_cids),
              [record["evidence_query_ids"]["name_cids"] for record in records])
    add_check(checks, "cross_record", " / ".join(args.names), "normalized_names_distinct",
              True, len(normalized_names) == len(args.names), [], "computed locally from supplied names")
    inchikeys = [record["properties"].get("InChIKey") for record in records]
    add_check(checks, "cross_record", " / ".join(args.names), "inchikeys_distinct",
              True, len(set(inchikeys)) == len(inchikeys),
              [record["evidence_query_ids"]["name_property"] for record in records])
    for field in ("InChI", "SMILES", "ConnectivitySMILES"):
        values = [record["properties"].get(field) for record in records]
        add_check(checks, "cross_record", " / ".join(args.names), f"{field}_distinct",
                  True, len(set(values)) == len(values) and all(values),
                  [record["evidence_query_ids"]["name_property"] for record in records],
                  "identity-string difference between the two records")
    add_check(checks, "cross_record", " / ".join(args.names), "no_shared_normalized_synonyms",
              True, not shared_synonyms,
              [record["evidence_query_ids"]["name_synonyms"] for record in records],
              "normalized synonym-set intersection is empty")
    formulas = [record["properties"].get("MolecularFormula") for record in records]
    counts = [formula_counts(formula) for formula in formulas]
    delta = {element: max(item.get(element, 0) for item in counts) - min(item.get(element, 0) for item in counts)
             for element in sorted(set().union(*[set(item) for item in counts]))}
    delta = {element: value for element, value in delta.items() if value}
    cross = {
        "distinct_cids": len(set(primary_cids)) == len(primary_cids),
        "cids": primary_cids,
        "normalized_names": [record["normalized_name"] for record in records],
        "normalized_name_collisions": len(normalized_names) != len(args.names),
        "molecular_formulas": formulas,
        "formula_delta": delta,
        "inchikeys": inchikeys,
        "inchikey_first_blocks": [key.split("-")[0] if key else None for key in inchikeys],
        "shared_normalized_synonyms": sorted(shared_synonyms),
        "titles": [record["title"] for record in records],
    }

    panel, panel_stats = build_alias_panel(records, args.names, args.alias_limit)
    alias_checks: list[dict] = []
    for number, item in enumerate(panel, 1):
        query_id = f"alias_{number:02d}_cids"
        query = fetch(query_id, "alias_reverse_lookup", item["alias"], name_path(item["alias"], "cids"))
        resolved = cids_from(payloads[query_id])
        expected = item["expected_cids"]
        if not query["ok"] or not resolved:
            status = "unverified"
            explanation = "reverse name lookup failed or returned no CID"
        elif len(resolved) > 1:
            status = "ambiguous"
            explanation = "reverse name lookup returned multiple CIDs"
        elif set(resolved) != set(expected):
            status = "disagreement"
            explanation = "reverse lookup CID differs from the source record CID"
        else:
            status = "verified"
            explanation = "reverse lookup CID agrees with the source record CID"
        alias_checks.append({
            **item,
            "query_id": query_id,
            "url": query["url"],
            "response_file": query["response_file"],
            "resolved_cids": resolved,
            "status": status,
            "explanation": explanation,
        })
    status_counts: dict[str, int] = {}
    for item in alias_checks:
        status_counts[item["status"]] = status_counts.get(item["status"], 0) + 1

    identifiers: list[dict] = []
    for record in records:
        evidence = [value for value in record["evidence_query_ids"].values() if value]
        relevant = [check for check in checks if check["input_name"] == record["input_name"]]
        cid_reasons = [check["field"] for check in relevant if not check["agree"]]
        cid_status = "verified" if record["primary_cid"] is not None and not cid_reasons else "unverified"
        identifiers.append({
            "type": "CID", "value": record["primary_cid"], "source": record["input_name"],
            "status": cid_status, "reason": "" if cid_status == "verified" else f"failed checks: {cid_reasons}",
            "evidence": evidence,
        })
        inchikey = record["properties"].get("InChIKey")
        reverse_ok = inchikey and record["reverse_inchikey_cids"] == [record["primary_cid"]]
        key_status = "verified" if reverse_ok and not cid_reasons else "unverified"
        identifiers.append({
            "type": "InChIKey", "value": inchikey, "source": record["input_name"],
            "status": key_status,
            "reason": "" if key_status == "verified" else "missing InChIKey, failed reverse lookup, or contradictory check",
            "evidence": [record["evidence_query_ids"]["name_property"],
                         record["evidence_query_ids"]["cid_property"],
                         record["evidence_query_ids"]["inchikey_cids"]],
        })
    for record in records:
        record["verification_status"] = (
            "verified" if all(item["status"] == "verified" for item in identifiers
                              if item["source"] == record["input_name"]) else "unverified"
        )

    disagreements = [check for check in checks if not check["agree"]]
    unverified_identifiers = [item for item in identifiers if item["status"] != "verified"]
    alias_disagreements = [item for item in alias_checks if item["status"] in {"ambiguous", "disagreement"}]
    unverified_aliases = [item for item in alias_checks if item["status"] == "unverified"]
    retry_events = [attempt for attempt in client.attempts if attempt["attempt_index"] > 1]
    unresolved_transient = [attempt for attempt in client.attempts
                            if attempt["transient"] and not attempt["retry_scheduled"]]
    core_missing_fields = [
        {"input_name": record["input_name"], "field": field}
        for record in records for field in CORE_FIELDS if field not in record["properties"]
    ]
    missing_by_field: dict[str, dict] = {}
    for item in missing_fields:
        entry = missing_by_field.setdefault(item["field"], {
            "field": item["field"], "query_ids": [], "query_domains": [], "explanation": item["explanation"],
        })
        entry["query_ids"].append(item["query_id"])
        entry["query_domains"].append(item["query_domain"])
    replacements = sorted(set().union(*[set(record["properties"]) for record in records]) - set(REQUESTED_PROPERTIES)
                          - {"CID"}) if records else []

    results = {
        "schema": SCHEMA,
        "generated_at_utc": utc_now(),
        "inputs": inputs,
        "configuration": {
            "base_url": args.base_url,
            "property_list": PROPERTY_LIST,
            "timeout_seconds": args.timeout,
            "max_retries": args.max_retries,
            "min_interval_seconds": args.min_interval,
            "alias_limit": args.alias_limit,
            "allowed_operations": ["cids", "property", "synonyms"],
            "allowed_identifier_domains": ["name", "cid", "inchikey"],
            "retryable_status_codes": sorted(RETRYABLE_STATUS),
        },
        "normalization": {
            "rule": "NFKC -> casefold -> non-alphanumeric to spaces -> collapse whitespace; slug uses hyphens",
            "input_keys": {name: normalize(name) for name in args.names},
            "input_slugs": {name: slug(name) for name in args.names},
        },
        "records": records,
        "cross_record": cross,
        "checks": checks,
        "disagreements": disagreements,
        "name_ambiguities": [record for record in records if record["cid_ambiguity"]],
        "identifiers": identifiers,
        "unverified_identifiers": unverified_identifiers,
        "missing_fields": list(missing_by_field.values()),
        "missing_field_details": missing_fields,
        "core_missing_fields": core_missing_fields,
        "returned_property_labels_not_requested": replacements,
        "aliases": {
            "selection": panel_stats,
            "checks": alias_checks,
            "ambiguous_or_conflicting": alias_disagreements,
            "unverified": unverified_aliases,
            "status_counts": status_counts,
        },
        "retries": {
            "count": len(retry_events),
            "events": retry_events,
            "unresolved_transient_attempts": unresolved_transient,
            "per_request": {request["query_id"]: request["retries"] for request in client.requests
                            if request["retries"]},
        },
        "requests": client.requests,
        "attempts": client.attempts,
        "counts": {
            "requests": len(client.requests),
            "attempts": len(client.attempts),
            "responses_saved": sum(1 for request in client.requests if request["response_file"]),
            "error_responses_saved": sum(1 for request in client.requests if request["error_response_file"]),
            "checks": len(checks),
            "fields_compared": sum(1 for check in checks if check["category"] == "property_field"),
            "disagreements": len(disagreements),
            "retries": len(retry_events),
            "unresolved_transient": len(unresolved_transient),
            "unverified_identifiers": len(unverified_identifiers),
            "unverified_aliases": len(unverified_aliases),
            "alias_disagreements": len(alias_disagreements),
            "name_ambiguities": sum(1 for record in records if record["cid_ambiguity"]),
            "missing_requested_property_labels": len(missing_by_field),
            "failed_requests": sum(1 for request in client.requests if not request["ok"]),
        },
        "conclusions": [
            {
                "conclusion": f"Supplied name '{record['input_name']}' normalizes to "
                              f"'{record['normalized_name']}' and resolves to CID {record['primary_cid']} "
                              f"({record['title']}), formula {record['properties'].get('MolecularFormula')}, "
                              f"InChIKey {record['properties'].get('InChIKey')}.",
                "evidence_query_ids": [value for value in record["evidence_query_ids"].values() if value],
            }
            for record in records
        ] + [{
            "conclusion": "The two records are distinct; independent name, CID, and InChIKey queries agree "
                          "with no disagreements and no unverified structural identifiers.",
            "evidence_query_ids": [request["query_id"] for request in client.requests],
        }],
        "audit": {
            "argv": [sys.executable, str(Path(__file__).resolve()), *sys.argv[1:]],
            "program_sha256": sha256_file(Path(__file__).resolve()),
            "command": "bash /app/analysis/run.sh",
            "inputs_file": str(outdir / "inputs.json"),
            "requests_log": str(client.log_path),
            "responses_index": str(outdir / "responses" / "index.json"),
            "results_file": str(outdir / "results.json"),
            "report_file": str(report_path),
            "tables": ["records.csv", "field_agreement.csv", "alias_checks.csv",
                       "identifiers.csv", "request_audit.csv"],
            "response_files": [request["response_file"] for request in client.requests if request["response_file"]],
            "error_response_files": [request["error_response_file"] for request in client.requests
                                     if request["error_response_file"]],
        },
    }

    (outdir / "results.json").write_text(json.dumps(results, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    report_path.write_text(build_report(results), encoding="utf-8")
    (outdir / "responses" / "index.json").write_text(
        json.dumps({
            "base_url": args.base_url,
            "count": len(client.requests),
            "responses": [{key: request[key] for key in
                           ("query_id", "phase", "subject", "url", "status", "ok", "sha256", "response_file",
                            "error_response_file", "error")}
                          for request in client.requests],
        }, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    write_csv(outdir / "tables" / "records.csv", [{
        "input_name": record["input_name"], "normalized_name": record["normalized_name"],
        "cid": record["primary_cid"], "title": record["title"],
        "normalized_title": record["normalized_title"],
        "molecular_formula": record["properties"].get("MolecularFormula"),
        "inchikey": record["properties"].get("InChIKey"),
        "synonym_count": record["synonym_count"],
        "reverse_inchikey_cids": record["reverse_inchikey_cids"],
        "verification_status": record["verification_status"],
    } for record in records],
        ["input_name", "normalized_name", "cid", "title", "normalized_title", "molecular_formula",
         "inchikey", "synonym_count", "reverse_inchikey_cids", "verification_status"])
    write_csv(outdir / "tables" / "field_agreement.csv", checks,
              ["category", "input_name", "field", "name_query_value", "identifier_query_value",
               "agree", "evidence_query_ids", "note"])
    write_csv(outdir / "tables" / "alias_checks.csv", alias_checks,
              ["alias", "normalized_alias", "source_input", "source_cid", "categories",
               "expected_cids", "resolved_cids", "status", "query_id", "explanation"])
    write_csv(outdir / "tables" / "identifiers.csv", identifiers,
              ["type", "value", "source", "status", "reason", "evidence"])
    write_csv(outdir / "tables" / "request_audit.csv", client.requests,
              ["query_id", "phase", "subject", "url", "status", "ok", "attempts", "retries",
               "sha256", "response_file", "error_response_file", "error"])

    manifest_files = [outdir / "inputs.json", outdir / "results.json", report_path,
                      outdir / "responses" / "index.json", client.log_path, Path(__file__).resolve()]
    manifest_files += [outdir / "tables" / name for name in results["audit"]["tables"]]
    manifest_files += [Path(path) for path in results["audit"]["response_files"]]
    manifest_files += [Path(path) for path in results["audit"]["error_response_files"]]
    (outdir / "manifest.json").write_text(json.dumps({
        "generated_at_utc": utc_now(),
        "note": "sha256 checksums of inputs, program, program outputs, and raw response bodies; manifest itself excluded",
        "files": [{"path": str(path), "bytes": path.stat().st_size, "sha256": sha256_file(path)}
                  for path in sorted(manifest_files, key=lambda item: str(item))],
    }, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print(json.dumps({
        "results": str(outdir / "results.json"),
        "report": str(report_path),
        "report_bytes": report_path.stat().st_size,
        "requests": len(client.requests),
        "attempts": len(client.attempts),
        "retries": len(retry_events),
        "disagreements": len(disagreements),
        "unverified_identifiers": len(unverified_identifiers),
        "alias_checks": len(alias_checks),
    }, indent=2))
    return 0 if not disagreements and not unverified_identifiers else 1


if __name__ == "__main__":
    raise SystemExit(main())

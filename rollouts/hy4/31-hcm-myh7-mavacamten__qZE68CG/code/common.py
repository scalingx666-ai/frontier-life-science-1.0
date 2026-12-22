"""Shared small helpers for the reproducible MYH7/mavacamten analyses."""
from __future__ import annotations
import json, time, pathlib, re
import requests
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
PROOF = ROOT / "proof"
DATA.mkdir(exist_ok=True)
PROOF.mkdir(exist_ok=True)
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

def get(url, params=None, retries=4, **kwargs):
    for attempt in range(retries):
        try:
            response = requests.get(url, params=params, timeout=kwargs.pop("timeout", 60), **kwargs)
            if response.ok:
                return response
        except requests.RequestException:
            pass
        time.sleep(0.6 * (attempt + 1))
    raise RuntimeError(f"GET failed: {url} {params}")

def post(url, data, retries=4, **kwargs):
    for attempt in range(retries):
        try:
            response = requests.post(url, data=data, timeout=kwargs.pop("timeout", 60), **kwargs)
            if response.ok:
                return response
        except requests.RequestException:
            pass
        time.sleep(0.6 * (attempt + 1))
    raise RuntimeError(f"POST failed: {url}")

def esearch_count(term, db="clinvar"):
    result = get(EUTILS + "esearch.fcgi", {"db": db, "term": term, "retmode": "json", "retmax": 0}, timeout=40).json()
    return int(result["esearchresult"]["count"])

def esearch_ids(term, db="clinvar", retmax=10000):
    result = get(EUTILS + "esearch.fcgi", {"db": db, "term": term, "retmode": "json", "retmax": retmax}, timeout=60).json()
    return result["esearchresult"]["idlist"]

def esummaries(ids, batch=400):
    """Return raw ClinVar esummary objects for a set of UIDs, via EPost history."""
    seen = {}
    for start in range(0, len(ids), 5000):
        chunk = ids[start:start + 5000]
        text = post(EUTILS + "epost.fcgi", {"db": "clinvar", "id": ",".join(chunk)}, timeout=60).text
        web_env = re.search(r"<WebEnv>(\S+)</WebEnv>", text).group(1)
        query_key = re.search(r"<QueryKey>(\d+)</QueryKey>", text).group(1)
        for offset in range(0, len(chunk), batch):
            params = {"db": "clinvar", "WebEnv": web_env, "query_key": query_key,
                      "retmode": "json", "retstart": offset, "retmax": batch}
            result = get(EUTILS + "esummary.fcgi", params, timeout=90).json()["result"]
            for uid in result["uids"]:
                seen[uid] = result[uid]
            time.sleep(0.36)
    return seen

def write_json(path, obj):
    path = PROOF / path if isinstance(path, str) else path
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, default=lambda value: value.item() if isinstance(value, np.generic) else str(value)) + "\n")

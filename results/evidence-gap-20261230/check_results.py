#!/usr/bin/env python3
"""Offline check for the evidence-gap diagnostics."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "bench"))
from analyze_evidence_gap import compute  # noqa: E402

summary = json.loads((HERE / "summary.json").read_text(encoding="utf-8"))
assert summary == compute(), "summary.json is stale"
assert summary["records"]["total"] == 330
assert summary["records"]["judged"] == 325
assert summary["records"]["strict"] == 100
assert sum(summary["link_verdict_pairs"].values()) == 325
assert summary["one_link_only"]["drug_supported_disease_inconclusive"] == 112
assert summary["one_link_only"]["disease_supported_drug_inconclusive"] == 27
assert summary["established_01_24"]["drug_supported_disease_inconclusive"] == 93
assert summary["established_01_24"]["disease_supported_drug_inconclusive"] == 13
assert summary["established_01_24"]["wide_gap_tasks"] == ["01", "04", "08", "18", "21"]
assert summary["rigor_without_closure"] == {
    "nonstrict_judged": 225,
    "method_honesty_ge4": 194,
    "method_honesty_ge4_and_both_links_ge3": 148,
}
assert summary["partial_success"] == {
    "total": 96, "method_honesty_ge4": 96, "both_links_ge3": 96,
    "stall_disease": 78, "stall_drug": 18,
}
assert summary["lower_link"] == {"disease_lower": 141, "drug_lower": 64, "tie": 120}
assert len(summary["agents"]) == 10
assert all(a["gap"] > 0 for a in summary["agents"].values())
assert summary["task_support"]["drug_more_tasks"] == 23
assert summary["task_support"]["disease_more_tasks"] == 6
assert summary["task_support"]["tie_tasks"] == 4
assert summary["variance"]["task_r2"] > summary["variance"]["agent_r2"]
print("evidence-gap diagnostics verified")

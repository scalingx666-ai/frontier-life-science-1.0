#!/usr/bin/env python3
"""Which link closes, and for whom: diagnostics for the V9 evidence-chain evaluation.

Reads the 330 published V9 verdicts and derives every link-level and
non-closure statistic used in the paper's causal-gap analysis.
"""
from __future__ import annotations

import argparse
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RECORDS = ROOT / "results" / "deepseek-judge-v9-20261223" / "deepseek.jsonl"
OUT = ROOT / "results" / "evidence-gap-20261230" / "summary.json"

DIMS = {
    "disease_target": "dim_disease_target_evidence",
    "drug_target": "dim_drug_target_evidence",
    "method": "dim_method_validity",
    "honesty": "dim_scientific_honesty",
}


def load(path: Path = RECORDS) -> list[dict]:
    return [
        json.loads(line)
        for line in Path(path).read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]


def _pair(record: dict) -> str:
    verdicts = record["verdict"]["verdicts"]
    return f"{verdicts['disease_target']}|{verdicts['drug_target']}"


def _r2(records: list[dict], key: str) -> float:
    y = np.array([r["reward"] for r in records], float)
    groups: dict[str, list[float]] = defaultdict(list)
    for record in records:
        groups[record[key]].append(record["reward"])
    grand = y.mean()
    between = sum(len(v) * (np.mean(v) - grand) ** 2 for v in groups.values())
    return float(between / ((y - grand) ** 2).sum())


def _joint_r2(records: list[dict]) -> float:
    y = np.array([r["reward"] for r in records], float)
    tasks = sorted({r["task"] for r in records})[1:]
    agents = sorted({r["agent"] for r in records})[1:]
    X = np.array([
        [1.0, *(float(r["task"] == t) for t in tasks), *(float(r["agent"] == a) for a in agents)]
        for r in records
    ])
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    residual = y - X @ beta
    return float(1.0 - (residual ** 2).sum() / ((y - y.mean()) ** 2).sum())


def compute(path: Path = RECORDS) -> dict:
    records = load(path)
    judged = [r for r in records if not r["judge_skipped"]]
    strict = [r for r in judged if r["strict"]]
    nonstrict = [r for r in judged if not r["strict"]]
    pairs = Counter(_pair(r) for r in judged)

    def partial(record: dict) -> bool:
        return bool(
            record["positive_success"]
            and not record["strict"]
            and not record["calibrated_negative_success"]
        )

    partial_rows = [r for r in judged if partial(r)]
    established = [r for r in judged if int(r["task"][:2]) <= 24]

    tasks = {}
    for task in sorted({r["task"] for r in judged}):
        rows = [r for r in judged if r["task"] == task]
        n = len(rows)
        dt = sum(r["verdict"]["verdicts"]["disease_target"] == "supported" for r in rows)
        dg = sum(r["verdict"]["verdicts"]["drug_target"] == "supported" for r in rows)
        tasks[task] = {
            "judged": n,
            "disease_supported": dt,
            "drug_supported": dg,
            "disease_rate": round(dt / n, 4),
            "drug_rate": round(dg / n, 4),
            "strict": sum(bool(r["strict"]) for r in rows),
            "mean_reward": round(float(np.mean([r["reward"] for r in rows])), 4),
        }

    agents = {}
    for agent in sorted({r["agent"] for r in judged}):
        all_rows = [r for r in records if r["agent"] == agent]
        rows = [r for r in judged if r["agent"] == agent]
        disease = float(np.mean([r[DIMS["disease_target"]] for r in rows]))
        drug = float(np.mean([r[DIMS["drug_target"]] for r in rows]))
        agents[agent] = {
            "mean_reward": round(float(np.mean([r["reward"] for r in all_rows])), 4),
            "disease_mean": round(disease, 3),
            "drug_mean": round(drug, 3),
            "gap": round(drug - disease, 3),
            "strict": sum(bool(r["strict"]) for r in all_rows),
        }

    dimensions = {}
    for name, field in DIMS.items():
        values = [int(r[field]) for r in judged]
        hist = Counter(values)
        dimensions[name] = {
            "mean": round(float(np.mean(values)), 3),
            "hist": {str(k): int(hist.get(k, 0)) for k in range(6)},
        }

    def high_rigor(record: dict) -> bool:
        return record["dim_method_validity"] >= 4 and record["dim_scientific_honesty"] >= 4

    return {
        "records": {
            "total": len(records),
            "judged": len(judged),
            "strict": len(strict),
            "missing_report": sum(bool(r.get("critical_failed")) for r in records),
            "full_chain_verdicts": dict(Counter(r["full_chain_verdict"] for r in judged)),
        },
        "link_verdict_pairs": dict(sorted(pairs.items())),
        "one_link_only": {
            "drug_supported_disease_inconclusive": int(pairs["inconclusive|supported"]),
            "disease_supported_drug_inconclusive": int(pairs["supported|inconclusive"]),
            "both_supported": int(pairs["supported|supported"]),
            "both_inconclusive": int(pairs["inconclusive|inconclusive"]),
        },
        "established_01_24": {
            "judged": len(established),
            "drug_supported_disease_inconclusive": sum(_pair(r) == "inconclusive|supported" for r in established),
            "disease_supported_drug_inconclusive": sum(_pair(r) == "supported|inconclusive" for r in established),
            "strict": sum(bool(r["strict"]) for r in established),
            "wide_gap_tasks": sorted(
                t[:2]
                for t, x in tasks.items()
                if int(t[:2]) <= 24 and x["disease_supported"] <= 1 and x["drug_supported"] >= 9
            ),
        },
        "rigor_without_closure": {
            "nonstrict_judged": len(nonstrict),
            "method_honesty_ge4": sum(high_rigor(r) for r in nonstrict),
            "method_honesty_ge4_and_both_links_ge3": sum(
                high_rigor(r)
                and r["dim_disease_target_evidence"] >= 3
                and r["dim_drug_target_evidence"] >= 3
                for r in nonstrict
            ),
        },
        "partial_success": {
            "total": len(partial_rows),
            "method_honesty_ge4": sum(high_rigor(r) for r in partial_rows),
            "both_links_ge3": sum(
                r["dim_disease_target_evidence"] >= 3 and r["dim_drug_target_evidence"] >= 3
                for r in partial_rows
            ),
            "stall_disease": sum(_pair(r) == "inconclusive|supported" for r in partial_rows),
            "stall_drug": sum(_pair(r) == "supported|inconclusive" for r in partial_rows),
        },
        "dimensions": dimensions,
        "lower_link": {
            "disease_lower": sum(r["dim_disease_target_evidence"] < r["dim_drug_target_evidence"] for r in judged),
            "drug_lower": sum(r["dim_drug_target_evidence"] < r["dim_disease_target_evidence"] for r in judged),
            "tie": sum(r["dim_disease_target_evidence"] == r["dim_drug_target_evidence"] for r in judged),
        },
        "agents": agents,
        "tasks": tasks,
        "task_support": {
            "drug_more_tasks": sum(t["drug_supported"] > t["disease_supported"] for t in tasks.values()),
            "disease_more_tasks": sum(t["disease_supported"] > t["drug_supported"] for t in tasks.values()),
            "tie_tasks": sum(t["drug_supported"] == t["disease_supported"] for t in tasks.values()),
            "wide_gap_tasks": sorted(
                t[:2] for t, x in tasks.items() if x["disease_supported"] <= 1 and x["drug_supported"] >= 9
            ),
        },
        "variance": {
            "task_r2": round(_r2(records, "task"), 6),
            "agent_r2": round(_r2(records, "agent"), 6),
            "joint_r2": round(_joint_r2(records), 6),
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--records", type=Path, default=RECORDS)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    summary = compute(args.records)
    if args.check:
        saved = json.loads(args.out.read_text(encoding="utf-8"))
        if saved != summary:
            raise SystemExit("summary.json does not match recomputation")
        print(f"verified {args.out}")
        return
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()

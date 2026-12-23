#!/usr/bin/env python3
"""Offline checker for the 330-score V9 DeepSeek FreeHand rejudge."""
import csv, hashlib, json, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "results"))
from verify_v9 import reward  # noqa: E402

AGENTS = {'doubao','glm-5.4','minimax-m4','deepseek-v4.1-flash-1214-high','gpt-6.2-sol','gpt-6.3-astra-xhigh','grok-4.7-high','kimi-k3.1-pro','gpt-6-luna-medium','hy4'}
TASKS = sorted(p.name for p in ROOT.iterdir() if p.is_dir() and p.name[:2].isdigit())
assert len(TASKS) == 33

rows = list(csv.DictReader((HERE / "scores.csv").open(encoding="utf-8")))
recs = [json.loads(line) for line in (HERE / "deepseek.jsonl").read_text(encoding="utf-8").splitlines() if line.strip()]
assert len(rows) == len(recs) == 330, (len(rows), len(recs))
assert len({(r["agent"], r["task"]) for r in rows}) == 330
assert {r["agent"] for r in rows} == AGENTS
assert len({r["task"] for r in rows}) == 33

def resolve(raw, trial_dir):
    candidates = [raw]
    for sep in (" (", ":", ",", ";"):
        if sep in raw:
            candidates.append(raw.split(sep, 1)[0].strip())
    for cand in candidates:
        rel = cand
        if rel.startswith("/app/"):
            rel = rel[5:]
        elif rel == "/app":
            rel = "."
        elif rel.startswith("/"):
            continue
        if rel in (".", "proof", "analysis"):
            return True
        if rel.startswith("proof/"):
            sub = rel[len("proof/"):]
            if sub == "report.md" and (trial_dir / "report.md").is_file():
                return True
            if sub == "trajectory.json" and (trial_dir / "trajectory.json").is_file():
                return True
        if rel.startswith("analysis/"):
            if (trial_dir / "code" / rel[len("analysis/"):]).exists():
                return True
    return False

for row, rec in zip(rows, recs):
    assert row["agent"] == rec["agent"] and row["task"] == rec["task"] and row["trial"] == rec["trial"]
    assert rec.get("protocol_version") == "v9" and rec.get("reward_version") == "v9", rec["trial"]
    assert rec.get("judge_model") == "deepseek-v4-1-flash-1214-261214", rec["trial"]
    assert rec.get("judge") == "deepseek", rec["trial"]
    task_dir = ROOT / rec["task"]
    ref_text = (task_dir / "tests" / "knowledge_reference.md").read_text(encoding="utf-8")
    ref_sha = hashlib.sha256(ref_text.encode("utf-8")).hexdigest()
    assert rec.get("reference_injected") is True
    assert rec.get("reference_sha256") == ref_sha, rec["trial"]
    assert int(rec.get("reference_chars", -1)) == len(ref_text), rec["trial"]

    trial_dir = ROOT / "rollouts" / rec["agent"] / rec["trial"]
    assert trial_dir.is_dir(), trial_dir
    report_present = (trial_dir / "report.md").is_file()
    traj_present = (trial_dir / "trajectory.json").is_file()
    assert traj_present, trial_dir
    assert rec["gate_metrics"]["report"] == ("proof/report.md" if report_present else None), rec["trial"]
    assert rec["critical_failed"] == (not report_present), rec["trial"]

    if rec.get("judge_skipped"):
        assert rec["critical_failed"] is True, rec["trial"]
        assert float(rec["reward"]) == 0.0 and int(rec["positive_success"]) == 0, rec["trial"]
        assert int(rec["strict"]) == 0 and int(rec["calibrated_open_success"]) == 0 and int(rec["calibrated_negative_success"]) == 0
        assert rec["full_chain_verdict"] == "not_assessed", rec["trial"]
        result = reward.compute(
            task_id=rec["task"], dimensions={}, verdicts={}, gates=rec.get("gates", {}),
            metrics=rec["gate_metrics"], hard_gate_fired=[], critical_failed=True, judge_skipped=True,
        )
        assert result["reward"] == float(rec["reward"]) == 0.0, rec["trial"]
        continue

    assert rec.get("blinded") is True and rec["critical_failed"] is False, rec["trial"]
    verdict = rec["verdict"]
    assert verdict.get("protocol_version") == "v9" and verdict.get("blinded") is True, rec["trial"]
    assert verdict.get("reference_sha256") == ref_sha and int(verdict.get("reference_chars", -1)) == len(ref_text), rec["trial"]
    assert verdict.get("prompt_sha256"), rec["trial"]
    assert rec.get("prompt_sha256") == verdict.get("prompt_sha256"), rec["trial"]
    dims = verdict["dimensions"]
    gates = verdict["hard_gates"]
    verdicts = verdict["verdicts"]
    for name, item in dims.items():
        assert float(item["score"]) == float(row["dim_" + name]), (rec["trial"], name)
    for name, item in gates.items():
        assert int(bool(item["triggered"])) == int(row["gate_" + name]), (rec["trial"], name)

    cited = []
    for item in dims.values():
        cited.extend(item.get("evidence") or [])
    for item in gates.values():
        cited.extend(item.get("evidence") or [])
    unique = sorted({str(p).strip() for p in cited if str(p).strip()})
    valid = sum(1 for p in unique if resolve(p, trial_dir))
    missing = [p for p in unique if not resolve(p, trial_dir)]
    expected_audit = {
        "cited": len(unique),
        "valid": valid,
        "coverage": round(valid / len(unique), 3) if unique else 1.0,
        "missing": missing[:10],
    }
    assert rec.get("evidence_audit") == expected_audit, (rec["trial"], rec.get("evidence_audit"), expected_audit)

    fired = [k for k, v in gates.items() if v.get("triggered")]
    result = reward.compute(
        task_id=rec["task"], dimensions=dims, verdicts=verdicts, gates=rec.get("gates", {}),
        metrics=rec["gate_metrics"], hard_gate_fired=fired, critical_failed=False,
        judge_skipped=False, evidence_audit=rec.get("evidence_audit"),
    )
    assert float(rec["reward"]) == result["reward"], (rec["trial"], rec["reward"], result["reward"])
    assert float(row["reward"]) == float(rec["reward"]), rec["trial"]
    assert int(rec["positive_success"]) == int(result["positive_success"]), rec["trial"]
    assert int(rec["calibrated_open_success"]) == int(result["calibrated_open_success"]), rec["trial"]
    assert int(rec["calibrated_negative_success"]) == int(result["calibrated_negative_success"]), rec["trial"]
    assert rec["full_chain_verdict"] == verdicts["full_chain"], rec["trial"]
    assert int(rec["strict"]) == int(bool(result["positive_success"]) and verdicts["full_chain"] == "supported"), rec["trial"]
    rd = rec.get("reward_details", {})
    assert rd.get("reward") == rec["reward"] and rd.get("reward_version") == "v9", rec["trial"]

print("all 330 V9 DeepSeek FreeHand scores verified")

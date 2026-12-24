"""Check both published V9 result sets offline from a clean clone."""
import csv
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path
from statistics import mean

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "results"))
from verify_v9 import freehand_judge as fj, reward

def read(path):
    with (HERE / path).open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))

def digest(data):
    return hashlib.sha256(data).hexdigest()

def outcome(row):
    if int(row["strict"]):
        return "strict"
    if int(row["calibrated_negative_success"]):
        return "refuted"
    if int(row["positive_success"]):
        return "partial"
    return "open" if int(row["calibrated_open_success"]) else "neither"

baseline = read("../deepseek-judge-v9-20261223/scores.csv")
scores = read("scores.csv")
pairs = read("comparison.csv")
assert len(baseline) == len(pairs) == len({x["trial"] for x in pairs}) == 330
assert len(scores) == len({(x["judge"], x["trial"]) for x in scores}) == 660
for judge, model in [("kimi", "Kimi-K3.1-Pro"), ("glm", "GLM-5.3")]:
    rows = [x for x in scores if x["judge"] == judge]
    records = (HERE / (judge + ".jsonl")).read_text(encoding="utf8").splitlines()
    for original, pair, row, line in zip(baseline, pairs, rows, records, strict=True):
        rec = json.loads(line)
        for k in ("agent", "task", "trial"):
            assert original[k] == pair[k] == row[k] == rec[k]
        assert rec["commit"] == "0963c5f715a8db5b58790add426f3721bdf54304"
        tests = ROOT / rec["task"] / "tests"
        assert digest((tests / "rubric.toml").read_bytes()) == rec["rubric_sha256"]
        trial = ROOT / "rollouts" / rec["agent"] / rec["trial"]
        files = {"proof/" + name: trial / name for name in ("report.md", "trajectory.json") if (trial / name).is_file()}
        files.update({"analysis/" + p.relative_to(trial / "code").as_posix(): p
                      for p in (trial / "code").rglob("*") if p.is_file()})
        manifest = {name: digest(p.read_bytes()) for name, p in files.items()}
        assert digest(json.dumps(manifest, sort_keys=True).encode()) == rec["submission_sha256"]
        v = rec["breakdown"]
        q = v["judge"]
        assert v["model"] == rec["judge_model"] == row["model"] == model
        ref = digest((tests / "knowledge_reference.md").read_bytes())
        assert v["judge_reference_sha256"] == ref == original["reference_sha256"] == row["reference_sha256"]
        skip = "proof/report.md" not in files
        assert skip == bool(q.get("skipped")) == (row["critical"] == "True")
        if skip:
            assert rec["raw_verdict"] is None
        else:
            assert q["blinded"] and q["protocol_version"] == "v9" and q["reference_sha256"] == ref
            for key, value in fj._aggregate([fj.normalize(rec["raw_verdict"])]).items():
                assert q[key] == value
            for key, item in q["dimensions"].items():
                assert int(row[key]) == item["score"]
        fired = [k for k, gate in q["hard_gates"].items() if gate["triggered"]]
        z = reward.compute(rec["task"], q["dimensions"], q.get("verdicts", {}), v["gates"],
                           v["gate_metrics"], fired, skip, skip, evidence_audit=q.get("evidence_audit"))
        assert z == v["reward_details"]
        assert z["reward"] == rec["reward"] == float(row["reward"]) == float(pair[judge + "_reward"])
        full = q.get("verdicts", {}).get("full_chain", "not_assessed")
        assert row["full_chain_verdict"] == pair[judge + "_verdict"] == full
        assert rec["strict"] == int(row["strict"]) == int(z["positive_success"] and full == "supported")
        for key in ("positive_success", "calibrated_open_success", "calibrated_negative_success"):
            assert int(row[key]) == z[key]
        assert outcome(row) == rec["outcome"] == row["outcome"] == pair[judge + "_outcome"]
    summary = [r for r in read("leaderboard.csv") if r["judge"] == judge]
    assert len(summary) == len({r["agent"] for r in summary}) == 10
    for r in summary:
        group = [x for x in rows if x["agent"] == r["agent"]]
        assert len(group) == int(r["n"]) == 33
        assert round(mean(float(x["reward"]) for x in group), 6) == float(r["mean"])
        counts = Counter(map(outcome, group))
        assert all(counts[k] == int(r[k]) for k in ("strict", "partial", "open", "refuted", "neither"))
    print(model, "verified", len(rows), Counter(map(outcome, rows)))

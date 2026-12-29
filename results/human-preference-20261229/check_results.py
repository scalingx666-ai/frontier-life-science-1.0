#!/usr/bin/env python3
"""Offline consistency check for the human-preference pilot aggregates."""
import csv, json, statistics, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
summary = json.loads((HERE / "summary.json").read_text(encoding="utf-8"))
rows = list(csv.DictReader((HERE / "leaderboard.csv").open(encoding="utf-8")))
per = list(csv.DictReader((HERE / "per_task.csv").open(encoding="utf-8")))
assert len(rows) == 10 and len(per) == 10
assert summary["totals"]["votes"] == 456
assert summary["totals"]["tasks_with_votes"] == 10
assert summary["totals"]["completed_raters"] == 0
assert [int(r["human_rank"]) for r in rows] == list(range(1, 11))
assert sum(int(r["games"]) for r in rows) == 2 * 456
assert sum(int(r["wins"]) for r in rows) + sum(int(r["ties"]) for r in rows) + sum(int(r["losses"]) for r in rows) == 2 * 456
assert sum(int(r["votes"]) for r in per) == 456
assert abs(statistics.mean(float(r["spearman_human_bt_vs_v9_reward"]) for r in per) - summary["correlations"]["mean_per_task_spearman"]) < 0.001
assert summary["pairwise_agreement"]["all_votes"]["agree"] <= summary["pairwise_agreement"]["all_votes"]["decisive_non_reward_tie"]
print("human-preference pilot aggregates verified")

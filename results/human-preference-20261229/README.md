# Human pairwise preference layer (pilot, 2026-12-29)

This directory records the first anonymised human pairwise votes collected on
the blind evaluation platform. It is an auxiliary human-preference layer, not a
replacement for the automatic judge and not a validation of clinical truth.

## Protocol and coverage

Raters compare two anonymous submissions for one task at a time, with model
names, provider ids and judge scores removed. Each task has ten submissions and
45 unordered pairs; a rater completes all 33 tasks after 1,485 votes. The server
fits Bradley--Terry scores with a weak prior and ranks configurations globally
and per task.

Snapshot used here:

- 4 registered rater records, 456 votes in total, 45 human ties, 0 optional reasons.
- One expert rater completed all 45 pairs for tasks 01--10 (450 votes); a second
  rater contributed 6 votes on task 01; the other two registered records cast no
  votes. No rater completed all 33 tasks, and tasks 11--33 have no human votes.
- Because coverage is incomplete (10/33 tasks), this layer does not change any
  official benchmark reward, strict closure count or leaderboard rank. It adds a
  human-preference reference for the covered tasks and is reported with its scope.

## What the votes show

On the ten covered tasks, the human Bradley--Terry ordering is:

| Human rank | Configuration | Human win rate | Coverage | V9 mean (10 tasks) | V9 mean (33 tasks) |
|---:|---|---:|---:|---:|---:|
| 1 | MiniMax-M4 | 0.857 | 10 | 0.745 | 0.801 |
| 2 | gpt-6.2-sol | 0.780 | 10 | 0.761 | 0.811 |
| 3 | gpt-6.3-astra-xhigh | 0.764 | 10 | 0.731 | 0.710 |
| 4 | doubao-seed-evolving | 0.641 | 10 | 0.729 | 0.746 |
| 5 | HY4 | 0.549 | 10 | 0.655 | 0.751 |
| 6 | GLM-5.4 | 0.473 | 10 | 0.662 | 0.507 |
| 7 | Kimi-K3.1-Pro | 0.330 | 10 | 0.712 | 0.705 |
| 8 | Grok-4.7-high | 0.253 | 10 | 0.696 | 0.712 |
| 9 | DeepSeek-V4.1-Flash-1214-high | 0.217 | 10 | 0.656 | 0.723 |
| 10 | GPT-6-Luna-medium | 0.137 | 10 | 0.644 | 0.651 |

- Human Bradley--Terry score correlates with the V9 mean reward at Spearman
  rho = **0.83** on the ten covered tasks (rho = 0.64 against the full 33-task
  mean; rho = 0.65 against strict closure on all 33 tasks).
- On the 318 human comparisons where the two submissions do not have identical
  task-level V9 reward, the higher-reward submission agrees with the human
  winner in **238 pairs (74.8%)**; 93 additional pairs are reward ties. The
  primary rater alone gives 235/313 (75.1%).
- Per-task rank correlation between human Bradley--Terry scores and V9 reward
  has mean rho = **0.50** (range 0.22--0.82).
- Human preference and strict closure answer different questions: MiniMax-M4
  leads the human ordering while gpt-6.2-sol leads strict closure and the full
  33-task mean. A human layer broadens the benchmark from "can the chain be
  closed?" to "which analysis would a reader prefer?", and the current pilot
  already shows that the two orderings can diverge.

## Files

- `leaderboard.csv` — global human Bradley--Terry ranking, win/loss/tie counts,
  and V9 benchmark columns on all 33 tasks and on the ten covered tasks.
- `per_task.csv` — per-task votes, top human/V9 configuration, per-task
  Spearman correlation, and pairwise agreement counts.
- `summary.json` — machine-readable snapshot with totals, correlations and
  coverage notes.
- `human-vs-v9.pdf` / `.png` — human Bradley--Terry score against V9 mean and
  per-task Spearman correlations.
- `check_results.py` — recomputes the summary checks from the aggregate JSON
  and CSV files (no model calls, no raw votes).

Raw per-vote records and anonymous-to-model mappings stay local; they are not
published. The live platform now compares against the V9 benchmark table.

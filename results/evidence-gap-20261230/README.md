# Evidence-gap diagnostics (2026-12-30)

Derived link-level diagnostics over the 330 published V9 rollouts in
`results/deepseek-judge-v9-20261223/deepseek.jsonl`. Nothing in the published
V9 results is modified; this directory records the findings used in the paper's
causal-gap analysis.

## What the verdicts show

- 325 judge-scored rollouts (five lack the required report). Strict closure is
  100/330; 203 of 325 judged full-chain verdicts are inconclusive, 102 supported,
  8 refuted and 12 not assessed.
- The failure is one-sided. When one link is supported and the other is
  inconclusive, target--drug is supported in **112** rollouts and disease--target
  in **27** (325 judged). The same direction holds on the 24 established tasks
  (93 vs 13, n=236 judged) and in every one of the ten configurations.
- Five established tasks (01, 04, 08, 18, 21) have at most one configuration
  supporting disease--target while nine or ten support target--drug.
- Rigor is not the bottleneck: among the 225 judged rollouts without strict
  closure, **194** score >=4 on both method validity and honesty, and **148**
  also have both links at >=3. All 96 partial successes score >=4 on method and
  honesty and >=3 on both links; 78 stall on disease--target and 18 on
  target--drug.
- Score variance is task-bound: task identity explains **23.5%** of reward
  variance, configuration **16.8%**, and the additive model **40.3%**.

## Files

- `summary.json` — full derived statistics (verdict pairs, dimensions, agents,
  tasks, variance decomposition).
- `check_results.py` — recomputes `summary.json` from the source records and
  checks the published totals.

Rebuild and check from the repository root:

```bash
python3 bench/analyze_evidence_gap.py
python3 results/evidence-gap-20261230/check_results.py
```

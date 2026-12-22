# HY4 (混元) evaluation (DeepSeek-V4.1-Flash-1214 judge)

This directory contains an independent DeepSeek FreeHand evaluation of the 33
contributed HY4 (混元) rollouts added in PR #20 under `rollouts/hy4/`. It uses
the same judge protocol as [../deepseek-judge](../deepseek-judge/README.md),
[../deepseek-judge-three](../deepseek-judge-three/README.md) and
[../deepseek-judge-luna](../deepseek-judge-luna/README.md): DeepSeek-V4.1-Flash-1214
(`deepseek-v4-1-flash-1214-261214`, Ark API), FreeHand 0.1.5, low effort, one
sample, 900 s per-sample timeout, with the pinned Reward v7 snapshot in
`results/verify_v7/`. These 33 HY4 runs are a tenth contributed configuration and
are included in the ten-configuration paper figures, tables and statistics.

| Configuration | Rollouts | Mean Reward | Strict | Partial | Open | Neither | Hard gates |
|---|---:|---:|---:|---:|---:|---:|---:|
| HY4 (混元) | 33 | 0.758 | 4 | 23 | 3 | 3 | 1 |

Strict tasks: 02 (psoriasis, TYK2, deucravacitinib; 0.902), 13 (CML, BCR-ABL1,
imatinib; 0.902), 15 (NSCLC, EGFR, osimertinib; 0.832) and 25 (Fabry disease, GLA,
migalastat; 0.920). Full-chain verdicts: 26 inconclusive, 5 supported, 2 not
assessed. One run (task 28, HAE/KLKB1/lanadelumab) is blocked by the
`answer_lookup` hard gate and scores 0.0. Dimension means (disease-target /
drug-target / method / honesty): 3.61 / 3.73 / 4.12 / 4.91. Calibrated open
successes: tasks 03, 20 and 33.

## Protocol and comparability

- All 33 runs were supplied by the HY4 contributors as sanitized Harbor bundles
  (PR #20); this directory does not re-run any agent. The packaged
  `result.json` judge fields are the contributors' own HY4 FreeHand scores and
  are separate from this independent DeepSeek evaluation.
- Tasks 03, 10 and 27 are the contributors' scoped human/identity-only variants
  from a supplemental bundle; their trial directories use scoped slugs. They are
  mapped by task number to the canonical task slots for scoring, exactly like the
  scoped Kimi-K3.1-Pro and GPT-6-Luna-medium runs, and are judged against the
  repository's canonical task rubrics with that caveat. On the 30 standard tasks
  (excluding 03, 10 and 27) HY4 keeps 4 strict closures; the mean over those 30
  tasks is 0.808.
- The three scoped runs also keep their caveat in the blind evaluation page,
  where HY4 is included as a tenth anonymous submission for all 33 task slots.
- Verdicts and prompt hashes are stored per run; no judge credentials are
  written here.

## Files

- `scores.csv`: 33 rows with reward, flags, hard gates, four rubric dimensions,
  code-file count and elapsed time.
- `comparison.csv`: task × configuration reward matrix.
- `deepseek.jsonl`: one full validated verdict record per line (dimensions, hard
  gates, verdicts, prompt hash, submission statistics).
- `records/hy4/`: per-task judge records (`01.json`–`33.json`).
- `check_results.py`: offline verifier that recomputes every reward and flag from
  the released verdicts with the pinned Reward v7 snapshot (no model calls).

Verify with:

```sh
python3 results/deepseek-judge-hy4/check_results.py
```

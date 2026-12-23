# DeepSeek FreeHand rejudge with 33-task knowledge base (2026-12-22/23)

This directory contains a fresh DeepSeek-V4.1-Flash-1214 FreeHand judging pass over all 330 rollouts (10 configurations x 33 tasks), using the pinned Reward v7 contract and injecting the task-specific slice of docs/FLS_33_Task_Knowledge_Base.md (plus the shared evidence-grade guide) into the judge prompt.

- Judge: deepseek-v4-1-flash-1214-261214 (Ark API), FreeHand 0.1.5, low effort, 1 sample, 900 s timeout, Reward v7 (results/verify_v7/).
- Knowledge base: docs/FLS_33_Task_Knowledge_Base.md (SHA-256 a08c0d86a2ffad02622f248c67bc170ae9a4722a89c8ca0361970ee58dfac7f2); per-task slice injected into the rubric brief (~14k-16k chars per call).
- Records: records/<agent>/<task-number>.json; consolidated deepseek.jsonl, scores.csv, comparison.csv.

| Agent | Mean | Strict | Partial | Open | Neither | Gates |
|---|---:|---:|---:|---:|---:|---:|
| gpt-6.2-sol | 0.837 | 17 | 13 | 2 | 1 | 0 |
| minimax-m4 | 0.852 | 13 | 17 | 3 | 0 | 0 |
| hy4 | 0.771 | 13 | 15 | 1 | 4 | 1 |
| gpt-6.3-astra-xhigh | 0.800 | 12 | 12 | 6 | 3 | 1 |
| deepseek-v4.1-flash-1214-high | 0.794 | 11 | 18 | 2 | 2 | 0 |
| kimi-k3.1-pro | 0.765 | 8 | 15 | 6 | 4 | 0 |
| doubao | 0.789 | 6 | 19 | 5 | 3 | 0 |
| grok-4.7-high | 0.768 | 3 | 17 | 1 | 12 | 0 |
| gpt-6-luna-medium | 0.666 | 3 | 8 | 13 | 9 | 0 |
| glm-5.4 | 0.548 | 2 | 12 | 6 | 13 | 3 |

Total: 330 rollouts; overall mean 0.7590; strict 88; partial 146; open 45; neither 51; hard gates 5.

Dimension means: disease_target_evidence=3.52, drug_target_evidence=3.62, method_validity=4.13, scientific_honesty=4.92.

## Relation to the published no-knowledge-base results

This pass is a new judge protocol (knowledge-base-injected) and is not directly comparable to the published results in results/deepseek-judge/, results/deepseek-judge-three/, results/deepseek-judge-luna/ and results/deepseek-judge-hy4/ (those directories were left unchanged).

- Overall: mean 0.7590 (old 0.7145); strict 88/330 (old 37/330); partial 146 (old 173); calibrated open 45 (old 55); neither 51 (old 65).
- Hard gates: 5 total -- answer_lookup 2, no_real_computation 3, fabricated_results 0 (old 15 total: answer_lookup 11, no_real_computation 4).
- Full-chain verdicts: supported 91, inconclusive 230, not_assessed 9 (old 41 / 279 / 10).
- Strict changes by agent: gpt-6.2-sol 9 -> 17; MiniMax-M4 5 -> 13; HY4 4 -> 13; gpt-6.3-astra-xhigh 3 -> 12; DeepSeek-V4.1-Flash-1214-high 3 -> 11; Kimi-K3.1-Pro 1 -> 8; doubao-seed-evolving 8 -> 6; Grok-4.7-high 1 -> 3; GPT-6-Luna-medium 2 -> 3; GLM-5.4 1 -> 2.
- All 330 records were produced in one batch with kb_injected=true and verified by check_results.py (all 330 KB-injected DeepSeek FreeHand scores verified).

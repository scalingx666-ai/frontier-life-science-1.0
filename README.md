# The Missing Link: Frontier Agents Reconstruct Drug Engagement More Readily Than Disease Causation

**Frontier Life Science Bench 1.0.** An agent is given a disease, a candidate target and a drug, and must rebuild the evidence chain from public raw data without being handed the conclusion.

**Authors:** Scaling† (project leader, corresponding author; Independent Researcher), Jincheng Wang (Anhui University), Xiao Cui (University of Science and Technology of China), Haodong Li (The Chinese University of Hong Kong), Yaxuan Hu (Harbin Institute of Technology, Shenzhen), Zequn Xie (Zhejiang University), Ziqi Liu (Carnegie Mellon University). †Project leader and corresponding author: scalingx666@gmail.com. Contributions are listed in the paper.

[![GitHub](https://img.shields.io/badge/GitHub-scalingx666--ai%2Ffrontier--life--science--1.0-181717?logo=github)](https://github.com/scalingx666-ai/frontier-life-science-1.0)
[![Paper](https://img.shields.io/badge/Paper-PDF%20%C2%B7%20LaTeX-B31B1B)](docs/paper.pdf)
[![Harbor](https://img.shields.io/badge/Harbor-33%20tasks-4B5563)](https://github.com/harbor-framework/harbor)

[English](README.md) | [中文](README.zh-CN.md) · [Promo film](#promo-film) · [Paper PDF](docs/paper.pdf) · [LaTeX](docs/paper.tex) · [Overleaf source](docs/overleaf-source.zip)

The revised 13-page paper reports the unified V9 ten-configuration comparison (330 rollouts, DeepSeek judge with a judge-only per-task knowledge reference) and its central finding: frontier agents reconstruct target–drug engagement far more readily than disease–target causation. It also covers judge dependence, failure cases and the link-wise Reward v9 contract. The 330 reported scores are the V9 rejudge in `results/deepseek-judge-v9-20261223/`, the link-level diagnostics are in `results/evidence-gap-20261230/`, and earlier Reward v7 results remain archived in their original result directories.

## Promo film

| English · 84 s | 中文 · 84 秒 |
|:---:|:---:|
| [![Frontier Life Science 1.0 — Proof over prediction (English film, 84 s)](promo_video/out/poster_en.png)](promo_video/out/frontier_life_science_1.0_promo_en.mp4) | [![Frontier Life Science 1.0 — 让证据，成为答案（中文成片，84 秒）](promo_video/out/poster_zh.png)](promo_video/out/frontier_life_science_1.0_promo_zh.mp4) |
| [Watch / download English MP4](promo_video/out/frontier_life_science_1.0_promo_en.mp4) · [poster](promo_video/out/poster_en.png) | [观看 / 下载中文 MP4](promo_video/out/frontier_life_science_1.0_promo_zh.mp4) · [海报](promo_video/out/poster_zh.png) |

Both cuts are **84 s, 1920×1080, 30 fps** with an original synthesized score. They share the same motion timeline; only the on-screen copy differs. Source, timeline and reproduction guide: [`promo_video/README.md`](promo_video/README.md). Also streaming on Hugging Face: [English](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/promo_video/out/frontier_life_science_1.0_promo_en.mp4) · [中文](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/promo_video/out/frontier_life_science_1.0_promo_zh.mp4).

## What this benchmark measures

Each of the 33 Harbor tasks supplies a disease, a candidate target and a drug. The agent must use public raw data and its own code to assess two links:

1. **Disease → target:** is the target mechanistically involved, or merely associated with disease tissue?
2. **Target → drug:** does the drug engage or modulate that target, or only reverse a downstream phenotype?

The submission must include executable analysis and a Markdown report at **`/app/proof/report.md`** (at least 200 bytes). Code belongs in `/app/analysis` or `/app/proof`. A report without code cannot succeed, regardless of its conclusions.

The benchmark has **no `expected_verdict` field and no points for guessing a label**. Most triplets are established or plausible claims to reconstruct. Tasks 06, 07, 32 and 33 deliberately permit an open or contradicting result when direct engagement is not supported. The public source policy is **audited**, not a claim of perfect network isolation.

![Reward workflow](docs/assets/figure-pipeline.png)

## Results

Ten agent configurations are compared in one unified V9 comparison across 330 rollouts on all 33 tasks: doubao-seed-evolving (replacement 33-task rerun), GLM-5.4, MiniMax-M4, DeepSeek-V4.1-Flash-1214-high (high reasoning effort), gpt-6.2-sol, gpt-6.3-astra-xhigh (gpt-6.3-astra at xhigh reasoning effort), Grok-4.7-high, Kimi-K3.1-Pro (mixed 7,200/9,000/10,800 s budgets and modified scopes on tasks 03, 10 and 27), GPT-6-Luna-medium (GPT-6 Luna at medium reasoning effort; custom Codex bash-bridge runner, scoped tasks 03, 10 and 27) and HY4 (混元; 33 contributed Harbor rollouts, 30 standard tasks plus scoped human/identity-only variants on tasks 03, 10 and 27). Every rollout is scored with the official FreeHand verifier path by DeepSeek-V4.1-Flash-1214 as judge (FreeHand 0.1.5, low effort, one sample per rollout, 900 s timeout, Reward v9) with the judge-only per-task knowledge reference: 330 V9 records (325 judged and 5 missing-report critical failures). Earlier Reward v7 scores remain archived in the original result directories.

| Rank | Agent | Rollouts | Mean | Strict | Partial | Open | Ref. | Neither |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | gpt-6.2-sol | 33 | **0.811** | **16** | 10 | 2 | 1 | 4 |
| 2 | MiniMax-M4 | 33 | 0.801 | 15 | 13 | 1 | 0 | 4 |
| 3 | HY4 (混元) | 33 | 0.751 | 14 | 10 | 2 | 2 | 5 |
| 4 | DeepSeek-V4.1-Flash-1214-high | 33 | 0.723 | 11 | 11 | 7 | 0 | 4 |
| 5 | gpt-6.3-astra-xhigh | 33 | 0.710 | 11 | 8 | 7 | 1 | 6 |
| 6 | Grok-4.7-high | 33 | 0.712 | 9 | 8 | 3 | 0 | 13 |
| 7 | Kimi-K3.1-Pro | 33 | 0.705 | 8 | 10 | 6 | 1 | 8 |
| 8 | doubao-seed-evolving | 33 | 0.746 | 7 | 15 | 5 | 1 | 5 |
| 9 | GLM-5.4 | 33 | 0.507 | 5 | 6 | 5 | 2 | 15 |
| 10 | GPT-6-Luna-medium | 33 | 0.651 | 4 | 5 | 15 | 0 | 9 |

All ten configurations cover the same 33 tasks, so the means include timeouts, missing reports and collection failures. Ranked by strict full-chain closure (ties broken by mean Reward), gpt-6.2-sol ranks first (16/33 strict; mean 0.811), MiniMax-M4 second (15; 0.801), HY4 third (14; 0.751), DeepSeek-V4.1-Flash-1214-high fourth (11; 0.723), gpt-6.3-astra-xhigh fifth (11; 0.710), Grok-4.7-high sixth (9; 0.712), Kimi-K3.1-Pro seventh (8; 0.705), doubao-seed-evolving eighth (7; 0.746), GLM-5.4 ninth (5; 0.507) and GPT-6-Luna-medium tenth (4; 0.651). GPT-6-Luna-medium closes tasks 02, 12, 13 and 25 and contributes the largest calibrated-open set (15); restricted to the 30 standard tasks (excluding scoped 03, 10 and 27) it keeps 4/30 strict and mean 0.674, with HY4 and MiniMax-M4 both at 14 strict and HY4 ahead on the 30-task mean (0.809 vs 0.805). The strict and mean endpoints agree at the top but diverge lower down: doubao-seed-evolving is fourth by mean (0.746) but eighth by strict closures (7), while Kimi-K3.1-Pro has 8 strict closures with mean 0.705; GLM-5.4 keeps 5 strict closures despite the lowest mean (0.507) after six hard gates and two missing reports. HY4's tasks 03, 10 and 27 are scoped human/identity-only variants scored against the canonical task rubrics; on the 30 standard tasks it keeps 14 strict closures and mean 0.809. The DeepSeek judge is identical to the DeepSeek-V4.1-Flash-1214 base model evaluated at high effort; the earlier two-model Kimi-K3.1-Pro/GLM-5.3 two-judge subset (66 rollouts, 132 scores, Reward v7 protocol) preserves the model order and bounds judge dependence (see results/model-comparison).

**The central finding: a one-sided causal gap.** Across 325 judged rollouts, when exactly one link is supported and the other is inconclusive, target–drug is supported in 112 rollouts and disease–target in 27; the same direction holds on the 24 established tasks (93 vs 13) and in all ten configurations. Rigor is not the bottleneck: among 225 judged rollouts without strict closure, 194 score at least 4/5 on both method validity and honesty, and 148 also reach level 3 on both links; all 96 partial successes clear those thresholds, with 78 stalling on disease–target and 18 on target–drug. Method validity averages 4.08 and honesty 4.92 against 3.22/3.47 for the two links (100/330 strict closures). Task identity explains 23.5% of reward variance versus 16.8% for configuration (additive 40.3%), and tasks 25–33 average 0.673 versus 0.726 on tasks 01–24 (within-task range 0.718 versus 0.378). Judge rationales point to association-level disease evidence rather than missing analysis; excluding the 14 zeroed runs lifts GLM-5.4 from 0.507 to 0.669 and gpt-6.3-astra-xhigh from 0.710 to 0.781 while gpt-6.2-sol and MiniMax-M4 remain highest.

![Final benchmark ranking on the 33 tasks](docs/assets/figure-leaderboard.png)

*Final V9 benchmark ranking of ten configurations on all 33 tasks under the DeepSeek-V4.1-Flash-1214 FreeHand judge with the judge-only per-task knowledge reference; bars show strict full-chain closures (/33), ordered by strict count with ties broken by mean Reward, and mean Reward is printed at the right.*

![Outcome composition](docs/assets/figure-outcome-mix.png)

![The one-sided evidence gap](docs/assets/figure-evidence-gap.png)

*The one-sided evidence gap: link verdicts (112 target–drug-only vs 27 disease–target-only), rubric-score distributions, per-task support rates, and task-versus-configuration variance.*

Data: [comparison.csv](results/deepseek-judge-v9-20261223/comparison.csv) · [330 V9 scores](results/deepseek-judge-v9-20261223/scores.csv) · [offline checker](results/deepseek-judge-v9-20261223/check_results.py) · [V9 results README](results/deepseek-judge-v9-20261223/README.md) · [two-model two-judge subset](results/model-comparison/README.md) · [Kimi independent two-judge results](results/kimi-k3.1-pro/README.md) · [evidence-gap diagnostics](results/evidence-gap-20261230/README.md). Archived Reward v7 batches remain in `results/deepseek-judge*/`. Per-task heatmap in the paper appendix.

### Human pairwise layer (pilot, 2026-12-29)

An anonymous blind pairwise platform adds a human-preference layer to the benchmark. The first snapshot has 456 pairwise votes over tasks 01–10: one expert rater completed all 45 pairs on ten tasks (450 votes), and a second rater added six votes on task 01; no rater has completed all 33 tasks. On the ten covered tasks the human Bradley–Terry ordering correlates with the V9 mean reward at Spearman ρ = 0.83 (0.64 against the full 33-task mean), and among 411 human non-tie votes, 238 of the 318 comparisons with non-identical task-level reward (74.8%) agree with the higher-reward submission. Human preference ranks MiniMax-M4 first and gpt-6.2-sol second, while strict closure ranks gpt-6.2-sol first. With one primary rater and 10/33 tasks this is a preliminary human layer, not a judge validation or a change to official rankings. Aggregate files and figure: [results/human-preference-20261229/](results/human-preference-20261229/README.md).

## Evaluation configuration

### Agent rollouts

The configurations other than Kimi-K3.1-Pro, GPT-6-Luna-medium and HY4 ran through the same Codex CLI 0.174.0 harness on the 33 tasks with one rollout per task per configuration, hosted web search disabled and `wire_api = "responses"`. Task containers have 2 CPUs, 6 GB RAM, 20 GB disk, no GPU and public network; those runs used `[agent] timeout_sec = 7200` (2 h), `[verifier] timeout_sec = 5400` in a separate verifier container. The replacement doubao-seed-evolving rerun used the same model configuration with the current 21,600 s task timeout and replaces the earlier 33-task rollout; it completes all 33 reports, with task 15 supplied by a successful retry (0.8131). The Kimi-K3.1-Pro runs used Harbor 0.28.0 and a local Responses-to-Chat adapter with mixed agent budgets (7,200 s on 17 tasks, 9,000 s on 7 and 10,800 s on 9); tasks 03 and 10 were restricted to human and drug data and task 27 used a modified drug identity audit, so it should be compared with those caveats (see `results/kimi-k3.1-pro/README.md`). The GPT-6-Luna-medium runs used a custom Codex CLI runner with a bash bridge into fresh Docker containers (2 CPUs, 6 GiB, 7,200 s budget, non-root; task revision `44e6146`), with `reasoning_effort: medium` in all 33 `result.json` files. Tasks 03 and 10 were limited to human observations and drug identity and task 27 substituted a compound-identity audit, so these three scoped runs should be read with that caveat; task 10 was retried after a launch failure and transport-encoding spans in 31 reports were recovered from the original commands (see `results/deepseek-judge-luna/README.md`). The HY4 (混元) runs are the 33 contributed Harbor bundles in `rollouts/hy4/` (recorded model `openai/hy4`), with 30 standard tasks and scoped human/identity-only variants on tasks 03, 10 and 27; they are scored against the canonical task rubrics with that scope caveat (see `results/deepseek-judge-hy4/README.md`).

| Field | doubao-seed-evolving | GLM-5.4 | MiniMax-M4 |
|---|---|---|---|
| Job `model_name` | `doubao-seed-evolving` | `glm-5.4` | `minimax-m4` |
| Trajectory model ID | `doubao-seed-evolving` | `GLM-5.4-baidu-oneapi` | `MiniMax-M4-baidu-oneapi` |
| Provider / gateway | `doubao_ark` · `https://ark.cn-beijing.volces.com/api/v3` | `codex_mixin` · `http://192.168.64.1:18856/v1` | `codex_mixin` · `http://192.168.64.1:18856/v1` |
| Context window | 1,048,576 | 1,000,000 | 1,000,000 |
| Auto-compaction token limit | 900,000 | 900,000 | 900,000 |
| Reasoning effort | not set in job YAML (Codex CLI default) | `medium` (33/33 `result.json`) | `medium` (33/33 `result.json`) |
| Hosted web search | disabled (`disable_web_search: true`) | disabled (`web_search = "disabled"`) | disabled (`web_search = "disabled"`) |
| Max observed single-request input | recorded in rollout trajectories | 280,973 tokens | 680,800 tokens |
| Source | `bench/codex-doubao-seed-evolving.job.yaml`; replacement rerun Dec 2026 | `rollouts/glm-5.4/*/result.json` + trajectory config dump | `rollouts/minimax-m4/*/result.json` + trajectory config dump |

The newer base model (`gpt-6.2-sol`) ran 33 rollouts through the same Codex CLI 0.174.0 harness; its `result.json` records `reasoning_effort: medium`, and its trajectory model ID is `gpt-6.2-sol-baidu-oneapi`. `gpt-6.3-astra-xhigh` used the gpt-6.3-astra base model and the same harness at `reasoning_effort: xhigh`; the `deepseek-v4.1-flash-1214-high` and `grok-4.7-high` rollouts used `reasoning_effort: high`, recorded in `rollouts/<model>/*/result.json`. `grok-4.7-high` has 32 reports (task 23 exited cleanly without `report.md`) and records `code_files: 0` on 10 tasks because analysis ran as inline heredocs; `kimi-k3.1-pro` has 33 reports from the mixed-budget Harbor runs described above. `gpt-6-luna-medium` has 33 complete reports from the custom bash-bridge runner at `reasoning_effort: medium`; its trajectory agent version is recorded as `unknown` and no context-window or compaction fields were dumped in these trajectories.

**Reference rollout configuration.** The first block is verbatim from `bench/codex-doubao-seed-evolving.job.yaml`. The second block reconstructs the settings recorded in the GLM-5.4 and MiniMax-M4 `result.json` files and trajectory `config.toml` dumps; the gateway address is the contributor's local one and must be replaced, and `model_name` switches to `minimax-m4` for MiniMax-M4.

```yaml
# doubao-seed-evolving (bench/codex-doubao-seed-evolving.job.yaml)
agents:
  - name: codex
    model_name: doubao-seed-evolving
    base_url: https://ark.cn-beijing.volces.com/api/v3
    kwargs:
      disable_web_search: true
      config:
        model_provider: doubao_ark
        model_context_window: 1048576
        model_auto_compact_token_limit: 900000
        model_providers:
          doubao_ark:
            name: Doubao Ark
            base_url: https://ark.cn-beijing.volces.com/api/v3
            wire_api: responses
            supports_websockets: false
            env_key: OPENAI_API_KEY
```

```yaml
# GLM-5.4: model_name: glm-5.4  (trajectory model: GLM-5.4-baidu-oneapi)
# MiniMax-M4: model_name: minimax-m4 (trajectory model: MiniMax-M4-baidu-oneapi)
agents:
  - name: codex
    model_name: glm-5.4
    kwargs:
      reasoning_effort: medium
      disable_web_search: true
      config:
        model_provider: codex_mixin
        model_context_window: 1000000
        model_auto_compact_token_limit: 900000
        web_search: disabled
        show_raw_agent_reasoning: true
        model_catalog_json: /etc/codex-mixin/mixin-models.json
        model_providers:
          codex_mixin:
            name: Codex Mixin
            base_url: http://192.168.64.1:18856/v1   # recorded gateway; replace with yours
            wire_api: responses
            supports_websockets: false
            env_key: OPENAI_API_KEY
```

Note on alignment: `reasoning_effort` was not explicitly set for doubao-seed-evolving (the Codex CLI default applied), while GLM-5.4, MiniMax-M4 and gpt-6.2-sol used `medium`, gpt-6.3-astra-xhigh used `xhigh`, and DeepSeek-V4.1-Flash-1214-high and Grok-4.7-high used `high`; Kimi-K3.1-Pro used provider-default thinking. Context windows are 1,048,576 for doubao-seed-evolving and 1,000,000 for GLM-5.4/MiniMax-M4, with compaction 900,000. The replacement doubao rerun used a 21,600 s task timeout instead of the original 7,200 s; GPT-6-Luna-medium used the 7,200 s budget and `medium` reasoning effort. Keep these values fixed when comparing new runs.

### Judges

| Field | Primary unified judge | Two-model judge subset |
|---|---|---|
| Judge models | `DeepSeek-V4.1-Flash-1214` (API model `deepseek-v4-1-flash-1214-261214`, Ark API) | `Kimi-K3.1-Pro` and `GLM-5.3` |
| Coverage | all 330 rollouts (10 configurations × 33), 330 V9 records (325 judged + 5 missing-report critical) | 66 rollouts (2 models × 33), 132 scores |
| Protocol | Reward v9; judge-only per-task knowledge reference; blinded copy; evidence audit | earlier Reward v7 subset; read-only artifact viewer |
| Harness | official `tests/verify/run.py` FreeHand path, FreeHand 0.1.5 (`freehand-ai==0.1.5`), `--provider openai-chat` | FreeHand 0.1.5, read-only artifact viewer |
| Judge reference | per-task `tests/knowledge_reference.md`, judge-only calibration (never evidence, never citable) | n/a |
| Reasoning effort | `low` (`--effort low`) | `low` |
| Samples | 1 per rollout (V9 all 330) | 1 per rollout per judge; up to 2 attempts on invalid JSON/timeout, first valid verdict kept |
| Timeout / turns | 900 s per sample (`JUDGE_FREEHAND_TIMEOUT=900`) | 2,400 s per sample, 18-turn limit |
| Temperature | 0.0 (task rubrics) | 0.0 (task rubrics) |
| Dimensions | `disease_target_evidence`, `drug_target_evidence`, `method_validity`, `scientific_honesty`, each 0–5 | same |
| Hard gates | `answer_lookup`, `fabricated_results`, `no_real_computation` | same |
| Verdicts | per-link and `full_chain`: `supported` / `refuted` / `inconclusive` / `not_assessed` | same |
| Artifact viewer | blinded read-only copy of the submission tree (`proof/report.md`, `proof/trajectory.json`, `analysis/` from rollout `code/`); no submitted code executed | read-only viewer (listing, reading, literal search, trajectory ranges); all 66 rollouts use per-step excerpts; both judges saw the same variant per rollout |
| Verdict records | `results/deepseek-judge-v9-20261223/deepseek.jsonl` and `scores.csv` (V9 primary); archived v7 batches in `results/deepseek-judge*/` | `results/model-comparison/kimi.jsonl`, `glm.jsonl`, `scores.csv`; Kimi rollouts also in `results/kimi-k3.1-pro/` |
| Caveat | judge model identical to the DeepSeek-V4.1-Flash-1214 base model, evaluated at high reasoning effort (self-judged row); two-model subset is earlier v7 protocol | GLM-5.3 shares a model family with GLM-5.4 |

Reference judge invocation used by the verifier (`tests/verify/freehand_judge.py`):

```bash
freehand -p "$GRADING_PROMPT" \
  --model "$JUDGE_MODEL" \
  --provider openai-chat \
  --api-base "$JUDGE_BASE_URL" \
  --api-key-env JUDGE_API_KEY \
  --json --effort low
```

The primary V9 DeepSeek judge runs the official verifier FreeHand path over a blinded copy of each rollout tree with the judge-only per-task knowledge reference; the earlier two-model two-judge subset used a read-only artifact viewer (no submitted code executed) under the Reward v7 protocol. Set `JUDGE_API_KEY`, `JUDGE_BASE_URL`, `JUDGE_MODEL`, `JUDGE_SAMPLES=1` and `JUDGE_EFFORT=low`; defaults and overrides live in `tests/verify/run.py` and each task's `tests/rubric.toml`.


## Reward

For each link, the judge assigns an integer evidence level from 0–5. Both raw levels are used directly; the earlier per-task ceilings were removed because a submission that actually proves the chain could be capped below the strict threshold by an a-priori ceiling.

\[
R=G\left[0.40d+0.35g+0.15p+0.10h_{\rm eff}\right](1-o)\,g_{\rm ground},\quad
p=0.6m+0.4\delta,\quad h_{\rm eff}=0.6h+0.4\delta
\]

All 330 scores reported here are the V9 rejudge in `results/deepseek-judge-v9-20261223/`: DeepSeek on Ark, one sample per rollout, blinded judge copy, evidence audit, missing-report critical gate and the judge-only per-task knowledge reference. The earlier Reward v7 scores remain archived in `results/deepseek-judge/`, `results/deepseek-judge-three/`, `results/deepseek-judge-luna/` and `results/deepseek-judge-hy4/` with their pinned `results/verify_v7/` checker snapshot.

where the four dimension scores are divided by 5 before weighting, \(\delta\) is the delivery factor (1 for report plus code, 0.5 for report only; a missing or <200-byte report is a critical gate with reward 0), \(o\) is the overclaim penalty applied as a direct multiplicative factor (0.4), \(g_{\rm ground}=0.5+0.5\times\) judge-citation coverage from the submission evidence audit (1.0 when no audit is present), and \(G\) is the deterministic hard-gate multiplier.

- **Floor.** `positive_success` requires both links ≥0.6, at least one link ≥0.8, method ≥0.6, honesty ≥0.6 and \(R\ge0.49\).
- **Strict full-chain success.** The floors above plus a `supported` full-chain verdict. This is the primary endpoint.
- **Two-link partial success.** The same positive floors without a supported full chain and without refuted-calibrated status. The code name is `positive_success`; the paper calls it partial because it does not require closure.
- **Calibrated open success.** A separate outcome for a real report and code, valid method and honesty, weakest link <0.6 and an `inconclusive` verdict. It does not masquerade as positive support.
- **Refuted.** `refuted` is accepted alongside supported/inconclusive/not_assessed; a well-supported refuted full chain with method/honesty floors and no overclaim enters calibrated-negative success, not positive support.
- **Verdict/score consistency.** `full_chain` is the deterministic conjunction of the two link verdicts; an `inconclusive` link caps its evidence score at 3 (not_assessed caps at 0). Multi-sample judge runs aggregate dimension scores by lower median, gates by majority and verdicts by majority. The judge runs on a blinded copy with model/provider identity metadata scrubbed and symlinks skipped.
- **Overclaiming.** Claiming support with a link below 0.6 applies a direct 0.4 multiplicative penalty to final reward, not just effective honesty.
- **Hard gates.** A missing required report, answer lookup, fabricated results or no real computation zero the reward when established by the judging protocol.

Strict, partial, calibrated-open and refuted outcomes are reported separately. There is no aggregate “negative-control accuracy” from a suite that is not designed as a set of negative controls.

## Judging

Each task's rubric sets `mode = "freehand"`: the verifier runs FreeHand **in place** over `/app`, where `/app/proof` and `/app/analysis` are mounted, so the judge opens whatever format the agent produced instead of being handed a file list. It walks the submission itself, reads the trajectory, and returns per-angle rubric scores, three hard gates and per-link plus full-chain verdicts as strict JSON. FreeHand is the only judge: if the binary is not installed the verifier raises instead of grading with a different protocol.

The unified ten-configuration comparison reports 330 V9 scores produced in one DeepSeek V9 pass with the judge-only per-task knowledge reference (325 judged and 5 missing-report critical failures). Earlier Reward v7 batches remain archived in `results/deepseek-judge*/`. On the earlier two-model subset, `Kimi-K3.1-Pro` and `GLM-5.3` scored the same 66 rollouts (132 extra scores) under Reward v7 with a read-only artifact viewer, an 18-turn limit and low effort to measure judge dependence; the 33 Kimi-K3.1-Pro rollouts also have an independent Kimi/GLM evaluation in `results/kimi-k3.1-pro/`. The benchmark verifier runs the same FreeHand protocol inside a sealed-egress container; the recipe below reproduces a score with that container.

The verifier image is deliberately minimal and its egress is allowlisted to the judge endpoint only, so nothing in a submission can fetch an answer while it is being graded.

### Reproducing a judge score from a published rollout

You do not need the 63 GB local `jobs/` working tree (git-ignored: it holds downloaded raw data, indexes and per-run containers); the published `rollouts/` bundles contain everything the judge reads. To run the benchmark verifier on a published rollout, use the per-task verifier container whose sealed egress is part of the scoring contract. Running the verifier Python directly on the host is not a valid reproduction: it skips the separate-container network allowlist that prevents a submission from fetching an answer while graded.

The verifier image is defined per task in `<task>/tests/Dockerfile` and pins `freehand-ai==0.1.5`; it mounts `/app` (the submission) and `/logs` (the harness trajectory). Build it and mount a rollout in the same layout Harbor produces. Only Docker and the endpoint credentials are needed on the host; nothing judge-related is installed there:

```bash
# 1. build the pinned verifier image for the task (e.g. task 30)
docker build -t fls-verify-30 30-pkd-pklr-mitapivat/tests

# 2. reconstruct the Harbor layout from the flat rollout bundle
R=rollouts/doubao/30-pkd-pklr-mitapivat__eTgfim8
S=$(mktemp -d)
mkdir -p "$S/app/proof" "$S/app/analysis" "$S/logs/agent"
cp "$R/report.md" "$S/app/proof/"
cp "$R/trajectory.json" "$S/logs/agent/"
cp -R "$R/code/." "$S/app/analysis/"

# 3. run the verifier entry point inside the container; JUDGE_* are injected, never baked in
export JUDGE_API_KEY=<your key>
export JUDGE_MODEL=deepseek-v4-1-flash-1214-261214
export JUDGE_BASE_URL=https://ark.cn-beijing.volces.com/api/v3
docker run --rm \
  -e JUDGE_API_KEY="$JUDGE_API_KEY" \
  -e JUDGE_BASE_URL="$JUDGE_BASE_URL" \
  -e JUDGE_MODEL="$JUDGE_MODEL" \
  -v "$S/app":/app -v "$S/logs":/logs fls-verify-30 \
  bash -lc "cp /logs/agent/trajectory.json /app/proof/ && /tests/test.sh"
# score lands in $S/logs/verifier/score_breakdown.json
```

The task-level `task.toml` sets `allowed_hosts = ["ark.cn-beijing.volces.com"]` for the verifier. Under Harbor, override the allowlist for a different gateway without editing the task, e.g. `harbor run -c <job.yaml> --allow-verifier-host <other-host> --verifier-env JUDGE_BASE_URL=https://<other-host>/api/v3`. When running `docker run` directly as above you control the network yourself; restrict it to the judge endpoint to preserve the sealed-egress contract (e.g. a custom Docker network with no general outbound route except that host).

Each cell is a single judge sample on a single rollout; a re-judge can move an evidence level by one notch while the verdict and hard gates stay the same, so small gaps such as the 0.010 between the top two agents under V9 are not a stable ranking.

### Using the judge knowledge base

Every task carries a verifier-only calibration file at `<task>/tests/knowledge_reference.md`, generated from `docs/FLS_33_Task_Knowledge_Base.md` by `bench/build_knowledge_reference.py`. The task Dockerfile copies it into the verifier image at `/tests/knowledge_reference.md`; `tests/verify/run.py` requires it and injects it into the FreeHand prompt as calibration material that is never evidence and may never be cited. The score breakdown records `protocol_version="v9"`, `judge.reference_sha256` / `judge_reference_sha256` and `reward_version="v9"`.

To rebuild the references after editing the knowledge base or adding a task:

```bash
python3 bench/build_knowledge_reference.py
python3 -m unittest discover -s bench -p 'test_*.py'
```

To run the judge with the reference on a rollout, use the verifier-container recipe above — no extra mount is needed because the reference is baked into each task's verifier image. To add your own reference to a custom task, write `tests/knowledge_reference.md` with a calibration-only header and add `COPY knowledge_reference.md /tests/knowledge_reference.md` to `tests/Dockerfile`; never expose the reference to the solver. Full instructions, schema and caveats are in [docs/JUDGE_KNOWLEDGE_BASE.md](docs/JUDGE_KNOWLEDGE_BASE.md).

## The 33 tasks

| # | Disease | Target | Drug |
|---|---|---|---|
| 01 | IPF | TNIK | rentosertib |
| 02 | Psoriasis | TYK2 | deucravacitinib |
| 03 | COVID-19 | AAK1 | baricitinib |
| 04 | Breast cancer | PRMT5 | pemrametostat |
| 05 | Asthma | IL4R | dupilumab |
| 06 | Alzheimer's disease | GLS | crizotinib |
| 07 | Osteoarthritis | CTSS | riluzole |
| 08 | Alzheimer's disease | TYK2 | deucravacitinib |
| 09 | Mesothelioma | BUB1 | BAY-1816032 |
| 10 | COVID-19 | PARP1 | CVL218 |
| 11 | Cystic fibrosis | CFTR F312del | ivacaftor |
| 12 | ccRCC | HIF-2A | belzutifan |
| 13 | CML | BCR-ABL1 | imatinib |
| 14 | HER2+ breast cancer | ERBB2 | trastuzumab |
| 15 | EGFR-mutant NSCLC | EGFR | osimertinib |
| 16 | BRAF melanoma | BRAF | vemurafenib |
| 17 | ATTR-CM | TTR | tafamidis |
| 18 | Migraine | CGRP receptor | erenumab |
| 19 | Allergic rhinitis | HRH1 | chlorphenamine |
| 20 | GERD / peptic ulcer | ATP4A/ATP4B | omeprazole |
| 21 | Pain and fever | PTGS1/PTGS2 | ibuprofen |
| 22 | Asthma | ADRB2 | salbutamol |
| 23 | Hypertension | CACNA1C | nifedipine |
| 24 | Gout | XDH | allopurinol |
| 25 | Fabry disease | GLA | migalastat |
| 26 | HFrEF | SGLT2 (SLC5A2) | dapagliflozin |
| 27 | Influenza A/B | PA endonuclease | baloxavir |
| 28 | Hereditary angioedema | KLKB1 | lanadelumab |
| 29 | ASCVD | ACLY | bempedoic acid |
| 30 | Pyruvate kinase deficiency | PKLR | mitapivat |
| 31 | Hypertrophic cardiomyopathy | MYH7 | mavacamten |
| 32 | Alzheimer's disease | MAPT | sildenafil |
| 33 | Asthma | NOS2 | beclomethasone |

All 33 tasks are scored in the unified comparison above; tasks 25–33 were added after the original 24 and use the same Reward contract.

## Run the evaluation

Requirements: Harbor 0.26+, Docker, an agent endpoint and a judge endpoint. The agent image includes RDKit, Biopython, pandas, SciPy and openpyxl; the per-task verifier image installs only `freehand-ai==0.1.5` (see `<task>/tests/Dockerfile`) and runs `tests/test.sh`. Credentials are read from the environment only; they are never written into an image or verdict.

| variable | used by | meaning |
|---|---|---|
| `OPENAI_API_KEY` | agent | key for the model endpoint in the job YAML |
| `JUDGE_API_KEY` | verifier | key for the FreeHand judge endpoint |
| `JUDGE_BASE_URL` | verifier | OpenAI-compatible base URL serving the judge model |
| `JUDGE_MODEL` | verifier | judge model, default `deepseek-v4-1-flash-1214-261214` (optional `JUDGE_SAMPLES`, default 1) |

### End-to-end: agent plus judge through Harbor

```bash
git clone https://github.com/scalingx666-ai/frontier-life-science-1.0.git
cd frontier-life-science-1.0
cp .env.example .env        # fill the four variables above
harbor run -c bench/codex-doubao-seed-evolving.job.yaml --env-file .env -y
# one task only: copy the job YAML and keep a single `tasks:` entry
```

Each trial runs the agent in its own container. Harbor then starts the separate verifier container for that task, which mounts `/app` (`proof/`, `analysis/`) and `/logs/agent/trajectory.json`, runs the FreeHand judge, and writes `verifier/score_breakdown.json` plus `verifier/reward.json` in the trial directory. `task.toml` allowlists only the judge host; to use another gateway, keep the task untouched and override at run time: `--allow-verifier-host <host> --verifier-env JUDGE_BASE_URL=https://<host>/api/v3`. Other job YAMLs in `bench/` are the batches used for the published sweeps; copy one and edit its `tasks:` list for a different subset.

### Offline verification of the reported scores

The 330 reported V9 scores come from `results/deepseek-judge-v9-20261223/`; its checker imports the pinned V9 snapshot in `results/verify_v9/`. The archived v7 batches (`results/deepseek-judge/`, `results/deepseek-judge-three/`, `results/deepseek-judge-luna/`, `results/deepseek-judge-hy4/`) and the earlier two-model subset (`results/model-comparison/`) keep their historical checkers with the pinned v7 snapshot in `results/verify_v7/`. All offline checkers reverse every reward and success flag without any model call:

```bash
python3 results/deepseek-judge-v9-20261223/check_results.py
python3 results/deepseek-judge/check_results.py
python3 results/deepseek-judge-three/check_results.py
python3 results/deepseek-judge-luna/check_results.py
python3 results/deepseek-judge-hy4/check_results.py
python3 results/model-comparison/check_results.py
```

### Offline checks (no judge call)

```bash
python3 -m compileall -q bench */tests/verify
python3 -m unittest discover -s bench -p 'test_*.py'
python3 bench/build_paper_tables.py
(cd <task>/tests && python3 -m verify.run --workspace <app> --logs <logs> --tests . --no-judge)
```

The last command runs the deterministic delivery, source-policy and reward gates only; without the LLM judge it writes `reward: 0` and is a contract check, not a model score.

## Results files

- `results/deepseek-judge-v9-20261223/`: the primary 330-rollout V9 DeepSeek rejudge with the judge-only per-task knowledge reference — `scores.csv`, `comparison.csv`, `deepseek.jsonl`, `README.md`, `records/`, `figures/` and `check_results.py`.
- `results/verify_v9/`: pinned V9 verifier snapshot imported by the V9 rejudge checker.
- `results/deepseek-judge/`: archived five-configuration Reward v7 batch — `scores.csv` (165 scores with flags and gates), `comparison.csv` (task × configuration), `deepseek.jsonl` (full validated verdicts), `README.md` and `check_results.py`.
- `results/deepseek-judge-three/`: archived Reward v7 three-configuration extension (Kimi-K3.1-Pro, DeepSeek-V4.1-Flash-1214-high, Grok-4.7-high) — `scores.csv` (99 scores), `comparison.csv`, `deepseek.jsonl`, `README.md`, `records/` and `check_results.py`.
- `results/deepseek-judge-luna/`: archived Reward v7 GPT-6-Luna-medium extension — `scores.csv` (33 scores), `comparison.csv`, `deepseek.jsonl`, `README.md`, `records/` and `check_results.py`.
- `results/deepseek-judge-hy4/`: archived Reward v7 HY4 (混元) extension — `scores.csv` (33 scores), `comparison.csv`, `deepseek.jsonl`, `README.md`, `records/hy4/` and `check_results.py`.
- `results/deepseek-judge-kb-20261222/`: earlier Reward v7 + knowledge-base-slice preliminary pass (330 records), superseded by V9 and kept as an ablation archive.
- `results/kimi-k3.1-pro/`: independent Kimi-K3.1-Pro/GLM-5.3 evaluation of the 33 Kimi rollouts (outside the unified DeepSeek table).
- `results/verify_v7/`: pinned Reward v7 verifier snapshot (`reward.py`, `freehand_judge.py`, `gates.py`) imported by the four historical `check_results.py` files.
- `results/model-comparison/`: the earlier two-model two-judge subset — `scores.csv` (132 rows), `comparison.csv` (task × agent × judge), `kimi.jsonl`, `glm.jsonl`, `README.md` and `check_results.py`.
- `rollouts/`: rollout bundles (trajectory, report, code) indexed by `rollouts/INDEX.json`.
- `docs/FLS_33_Task_Knowledge_Base.md` and `docs/JUDGE_KNOWLEDGE_BASE.md`: source knowledge base and judge-usage guide; each task's judge-only reference lives at `<task>/tests/knowledge_reference.md` and is generated by `bench/build_knowledge_reference.py`.
- `docs/assets/figure-*.pdf` and `.png`: paper and README figures generated by `bench/plot_paper_figures.py` (V9); additional V9 comparison figures are in `results/deepseek-judge-v9-20261223/figures/` from `bench/plot_v9_figures.py`.

## Repository layout

```text
NN-disease-target-drug/
  instruction.md          # public task statement and fixed deliverables
  task.toml               # resources, artifacts and network configuration
  environment/            # agent image
  tests/                  # rubric, gates, source audit, judge, reward
bench/                    # Harbor jobs, agentic judge, rescoring, plotting, tests
docs/                     # LaTeX paper, PDF and generated assets
AGENTS.md                 # implementation rules and pitfalls
CONTRIBUTING.md           # task and verifier review workflow
```

Verifier files are intentionally self-contained per task. A consistency test checks the shared implementations rather than importing code from the repository root at verification time.

## Contributing and citation

See [CONTRIBUTING.md](CONTRIBUTING.md) for the review workflow and [AGENTS.md](AGENTS.md) for the detailed contract. New tasks must include an achievable public-data route or an explicit open-evidence rationale, and pass offline delivery and scoring tests.

```bibtex
@misc{scaling2026frontier,
  title  = {The Missing Link: Frontier Agents Reconstruct Drug Engagement More Readily Than Disease Causation},
  author = {Scaling and Jincheng Wang and Xiao Cui and Haodong Li and Yaxuan Hu and Zequn Xie and Ziqi Liu},
  year   = {2026},
  note   = {Frontier Life Science Bench 1.0. Independent Researcher},
  url    = {https://github.com/scalingx666-ai/frontier-life-science-1.0}
}
```

Task text, verifier code and documentation retain the repository license. Upstream datasets, structures, papers and annotations retain their own licenses. This is a research benchmark, not clinical validation or medical advice.

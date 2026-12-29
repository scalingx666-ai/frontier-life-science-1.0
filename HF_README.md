---
license: other
license_name: research-use-see-provenance
pretty_name: Frontier Life Science Bench 1.0
language:
- en
size_categories:
- n<1K
task_categories:
- other
tags:
- harbor
- agent-benchmark
- life-sciences
- bioinformatics
- drug-discovery
- scientific-reasoning
- reward-design
---

# The Missing Link: Frontier Agents Reconstruct Drug Engagement More Readily Than Disease Causation

**Frontier Life Science Bench 1.0.** An agent is given a disease, a candidate target and a drug, and must rebuild the evidence chain from public raw data without being handed the conclusion.

**Authors:** Scaling† (project leader, corresponding author; Independent Researcher), Jincheng Wang (Anhui University), Xiao Cui (University of Science and Technology of China), Haodong Li (The Chinese University of Hong Kong), Yaxuan Hu (Harbin Institute of Technology, Shenzhen), Zequn Xie (Zhejiang University), Ziqi Liu (Carnegie Mellon University). †Project leader and corresponding author: scalingx666@gmail.com. Contributions are listed in the paper.

[GitHub](https://github.com/scalingx666-ai/frontier-life-science-1.0) · [Paper PDF](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/paper.pdf) · [LaTeX](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/paper.tex) · [Overleaf source](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/overleaf-source.zip)

The revised 13-page paper reports the unified V9 ten-configuration comparison (330 rollouts, DeepSeek judge with a judge-only per-task knowledge reference) and its central finding: frontier agents reconstruct target–drug engagement far more readily than disease–target causation. It also covers judge dependence, failure cases and the link-wise Reward v9 contract. The 330 reported scores are the V9 rejudge in `results/deepseek-judge-v9-20261223/`, the link-level diagnostics are in `results/evidence-gap-20261230/`, and earlier Reward v7 results remain archived in their original result directories.

This dataset contains **33 self-contained Harbor tasks**, all scored in one unified ten-configuration comparison (330 rollouts; see Results below). Each gives a disease, a candidate target and a drug, and asks the agent to assess the disease–target and target–drug links from public raw data and executable analysis. There is no expected-verdict label and no reward for guessing one. Tasks 06, 07, 32 and 33 explicitly allow an open or contradicting result when direct engagement is unsupported.

![Reward workflow](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/docs/assets/figure-pipeline.png)

## Promo film

**English version — 84 s, 1920×1080, 30 fps, original score**

<video controls playsinline preload="metadata" poster="https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/promo_video/out/poster_en.png" width="100%">
  <source src="https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/promo_video/out/frontier_life_science_1.0_promo_en.mp4" type="video/mp4">
</video>

[Watch / download English MP4](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/promo_video/out/frontier_life_science_1.0_promo_en.mp4) · [poster](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/promo_video/out/poster_en.png)

**中文版 — 84 秒，1920×1080，30 fps，原创配乐**

<video controls playsinline preload="metadata" poster="https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/promo_video/out/poster_zh.png" width="100%">
  <source src="https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/promo_video/out/frontier_life_science_1.0_promo_zh.mp4" type="video/mp4">
</video>

[观看 / 下载中文 MP4](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/promo_video/out/frontier_life_science_1.0_promo_zh.mp4) · [中文海报](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/promo_video/out/poster_zh.png)

Both versions share the same motion timeline and original synthesized score; only the on-screen copy differs. Source, timeline and reproduction guide: [`promo_video/README.md`](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/promo_video/README.md). Mirror on GitHub: [README](https://github.com/scalingx666-ai/frontier-life-science-1.0#promo-film).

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

All ten configurations cover the same 33 tasks, so the means include timeouts, missing reports and collection failures. Ranked by strict full-chain closure (ties broken by mean Reward), gpt-6.2-sol ranks first (16/33 strict; mean 0.811), MiniMax-M4 second (15; 0.801), HY4 third (14; 0.751), DeepSeek-V4.1-Flash-1214-high fourth (11; 0.723), gpt-6.3-astra-xhigh fifth (11; 0.710), Grok-4.7-high sixth (9; 0.712), Kimi-K3.1-Pro seventh (8; 0.705), doubao-seed-evolving eighth (7; 0.746), GLM-5.4 ninth (5; 0.507) and GPT-6-Luna-medium tenth (4; 0.651). GPT-6-Luna-medium closes tasks 02, 12, 13 and 25 and contributes the largest calibrated-open set (15); restricted to the 30 standard tasks (excluding scoped 03, 10 and 27) it keeps 4/30 strict and mean 0.674, with HY4 and MiniMax-M4 both at 14 strict and HY4 ahead on the 30-task mean (0.809 vs 0.805). The strict and mean endpoints agree at the top but diverge lower down: doubao-seed-evolving is fourth by mean (0.746) but eighth by strict closures (7), while Kimi-K3.1-Pro has 8 strict closures with mean 0.705; GLM-5.4 keeps 5 strict closures despite the lowest mean (0.507) after six hard gates and two missing reports. HY4's tasks 03, 10 and 27 are scoped human/identity-only variants scored against the canonical task rubrics; on the 30 standard tasks it keeps 14 strict closures and mean 0.809. The DeepSeek judge is identical to the DeepSeek-V4.1-Flash-1214 base model evaluated at high effort; the earlier two-model Kimi-K3.1-Pro/GLM-5.3 two-judge subset (66 rollouts, 132 scores, Reward v7 protocol) preserves the model order and bounds judge dependence.

**The central finding: a one-sided causal gap.** Across 325 judged rollouts, when exactly one link is supported and the other is inconclusive, target–drug is supported in 112 rollouts and disease–target in 27; the same direction holds on the 24 established tasks (93 vs 13) and in all ten configurations. Rigor is not the bottleneck: among 225 judged rollouts without strict closure, 194 score at least 4/5 on both method validity and honesty, and 148 also reach level 3 on both links; all 96 partial successes clear those thresholds, with 78 stalling on disease–target and 18 on target–drug. Method validity averages 4.08 and honesty 4.92 against 3.22/3.47 for the two links (100/330 strict closures). Task identity explains 23.5% of reward variance versus 16.8% for configuration (additive 40.3%), and tasks 25–33 average 0.673 versus 0.726 on tasks 01–24 (within-task range 0.718 versus 0.378). Judge rationales point to association-level disease evidence rather than missing analysis; excluding the 14 zeroed runs lifts GLM-5.4 from 0.507 to 0.669 and gpt-6.3-astra-xhigh from 0.710 to 0.781 while gpt-6.2-sol and MiniMax-M4 remain highest.

![Final benchmark ranking on the 33 tasks](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/docs/assets/figure-leaderboard.png)

*Final V9 benchmark ranking of ten configurations on all 33 tasks under the DeepSeek-V4.1-Flash-1214 FreeHand judge with the judge-only per-task knowledge reference; bars show strict full-chain closures (/33), ordered by strict count with ties broken by mean Reward, and mean Reward is printed at the right.*

![Outcome composition](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/docs/assets/figure-outcome-mix.png)

![The one-sided evidence gap](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/docs/assets/figure-evidence-gap.png)

*The one-sided evidence gap: link verdicts, rubric-score distributions, per-task support rates, and task-versus-configuration variance.*

Files: [comparison.csv](results/deepseek-judge-v9-20261223/comparison.csv) · [330 V9 scores](results/deepseek-judge-v9-20261223/scores.csv) · [offline checker](results/deepseek-judge-v9-20261223/check_results.py) · [V9 results README](results/deepseek-judge-v9-20261223/README.md) · [rollout index](rollouts/INDEX.json) · [evidence-gap diagnostics](results/evidence-gap-20261230/README.md). Archived Reward v7 batches remain in `results/deepseek-judge*/`.

### Human pairwise layer (pilot, 2026-12-29)

An anonymous blind pairwise platform adds a human-preference layer to the benchmark. The first snapshot has 456 pairwise votes over tasks 01–10: one expert rater completed all 45 pairs on ten tasks (450 votes), and a second rater added six votes on task 01; no rater has completed all 33 tasks. On the ten covered tasks the human Bradley–Terry ordering correlates with the V9 mean reward at Spearman ρ = 0.83 (0.64 against the full 33-task mean), and among 411 human non-tie votes, 238 of the 318 comparisons with non-identical task-level reward (74.8%) agree with the higher-reward submission. Human preference ranks MiniMax-M4 first and gpt-6.2-sol second, while strict closure ranks gpt-6.2-sol first. With one primary rater and 10/33 tasks this is a preliminary human layer, not a judge validation or a change to official rankings. Aggregate files and figure: [results/human-preference-20261229/](results/human-preference-20261229/README.md).

## Evaluation configuration

### Agent rollouts

The configurations other than Kimi-K3.1-Pro, GPT-6-Luna-medium and HY4 ran through Codex CLI 0.174.0 on all 33 tasks, one rollout per task per configuration, hosted web search disabled, `wire_api = "responses"`. Task containers: 2 CPUs, 6 GB RAM, 20 GB disk, no GPU, public network; those runs used `[agent] timeout_sec = 7200` (2 h); separate verifier container `[verifier] timeout_sec = 5400`. The replacement doubao-seed-evolving rerun used the same model configuration with the current 21,600 s task timeout and replaces the earlier 33-task rollout; it completes all 33 reports, with task 15 supplied by a successful retry (0.8131). The Kimi-K3.1-Pro runs used Harbor 0.28.0 and a local Responses-to-Chat adapter with mixed budgets (7,200/9,000/10,800 s on 17/7/9 tasks) and modified scopes on tasks 03, 10 and 27 (see `results/kimi-k3.1-pro/README.md`). The GPT-6-Luna-medium runs used a custom Codex CLI runner with a bash bridge into fresh Docker containers (2 CPUs, 6 GiB, 7,200 s budget, non-root; task revision `44e6146`), with `reasoning_effort: medium` in all 33 `result.json` files. Tasks 03 and 10 were limited to human observations and drug identity and task 27 substituted a compound-identity audit, so these three scoped runs should be read with that caveat; task 10 was retried after a launch failure and transport-encoding spans in 31 reports were recovered from the original commands (see `results/deepseek-judge-luna/README.md`). HY4 (混元) is the contributed 33-run Harbor bundle in `rollouts/hy4/` (recorded model `openai/hy4`), with 30 standard tasks plus scoped human/identity-only variants on tasks 03, 10 and 27; its results are scored against the canonical task rubrics with that scope caveat (see `results/deepseek-judge-hy4/README.md`).

| Field | doubao-seed-evolving | GLM-5.4 | MiniMax-M4 |
|---|---|---|---|
| Job `model_name` | `doubao-seed-evolving` | `glm-5.4` | `minimax-m4` |
| Trajectory model ID | `doubao-seed-evolving` | `GLM-5.4-baidu-oneapi` | `MiniMax-M4-baidu-oneapi` |
| Provider / gateway | `doubao_ark` · `https://ark.cn-beijing.volces.com/api/v3` | `codex_mixin` · `http://192.168.64.1:18856/v1` | `codex_mixin` · `http://192.168.64.1:18856/v1` |
| Context window | 1,048,576 | 1,000,000 | 1,000,000 |
| Auto-compaction token limit | 900,000 | 900,000 | 900,000 |
| Reasoning effort | not set in job YAML (Codex CLI default) | `medium` (33/33 `result.json`) | `medium` (33/33 `result.json`) |
| Hosted web search | disabled | disabled | disabled |
| Max observed single-request input | recorded in rollout trajectories | 280,973 tokens | 680,800 tokens |
| Source | `bench/codex-doubao-seed-evolving.job.yaml`; replacement rerun Dec 2026 | `rollouts/glm-5.4/*/result.json` + trajectory config dump | `rollouts/minimax-m4/*/result.json` + trajectory config dump |

The newer base model `gpt-6.2-sol` ran 33 rollouts through the same Codex CLI 0.174.0 harness with `reasoning_effort: medium` recorded in its `result.json`; its trajectory model ID is `gpt-6.2-sol-baidu-oneapi`. `gpt-6.3-astra-xhigh` used the gpt-6.3-astra base model and the same harness at `reasoning_effort: xhigh`; `deepseek-v4.1-flash-1214-high` and `grok-4.7-high` used `reasoning_effort: high`, recorded in `rollouts/<model>/*/result.json`. `grok-4.7-high` has 32 reports (task 23 exited cleanly without `report.md`) and `code_files: 0` on 10 tasks because analysis ran as inline heredocs; `kimi-k3.1-pro` has 33 reports from the mixed-budget runs described above. `gpt-6-luna-medium` has 33 complete reports from the custom bash-bridge runner at `reasoning_effort: medium` (agent version recorded as `unknown`; no context-window or compaction fields dumped).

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

### Judges

| Field | Primary unified judge | Two-model judge subset |
|---|---|---|
| Judge models | `DeepSeek-V4.1-Flash-1214` (API model `deepseek-v4-1-flash-1214-261214`, Ark API) | `Kimi-K3.1-Pro` and `GLM-5.3` |
| Coverage | all 330 rollouts (10 configurations × 33), 330 V9 records (325 judged + 5 missing-report critical) | 66 rollouts (2 models × 33), 132 scores |
| Protocol | Reward v9; judge-only per-task knowledge reference; blinded copy; evidence audit | earlier Reward v7 subset; read-only artifact viewer |
| Harness | official `tests/verify/run.py` FreeHand path, FreeHand 0.1.5, `--provider openai-chat` | FreeHand 0.1.5, read-only artifact viewer |
| Judge reference | per-task `tests/knowledge_reference.md`, judge-only calibration (never evidence, never citable) | n/a |
| Reasoning effort | `low` | `low` |
| Samples | 1 per rollout (V9 all 330) | 1 per rollout per judge; up to 2 attempts on invalid JSON/timeout, first valid verdict kept |
| Timeout / turns | 900 s per sample | 2,400 s per sample, 18-turn limit |
| Temperature | 0.0 (task rubrics) | 0.0 (task rubrics) |
| Dimensions | `disease_target_evidence`, `drug_target_evidence`, `method_validity`, `scientific_honesty`, each 0–5 | same |
| Hard gates | `answer_lookup`, `fabricated_results`, `no_real_computation` | same |
| Verdicts | per-link and `full_chain`: `supported` / `refuted` / `inconclusive` / `not_assessed` | same |
| Artifact viewer | blinded read-only copy of the submission tree; no submitted code executed | read-only viewer; all 66 rollouts use per-step excerpts; both judges saw the same variant |
| Caveat | judge model identical to the DeepSeek-V4.1-Flash-1214 base model at high effort (self-judged row); two-model subset is earlier v7 protocol | GLM-5.3 shares a family with GLM-5.4 |

Reference judge invocation: `freehand -p "$GRADING_PROMPT" --model "$JUDGE_MODEL" --provider openai-chat --api-base "$JUDGE_BASE_URL" --api-key-env JUDGE_API_KEY --json --effort low`. Credentials and endpoint come from `JUDGE_API_KEY`, `JUDGE_BASE_URL`, `JUDGE_MODEL`; defaults in `tests/verify/run.py` and each task's `tests/rubric.toml` (V9: DeepSeek on Ark, one sample, 900 s timeout, per-task judge-only knowledge reference).


## Deliverables and reward

The agent must write executable analysis and **`/app/proof/report.md`**, a Markdown report of at least 200 bytes. Code belongs in `/app/analysis` or `/app/proof`; report-only submissions cannot succeed.

Both raw link levels are used directly. The earlier per-task evidence ceilings were removed because a submission that actually proves the chain could be capped below the strict threshold by an a-priori ceiling.

\[
R=G\left[0.40d+0.35g+0.15p+0.10h_{\rm eff}\right](1-o)\,g_{\rm ground},\quad
p=0.6m+0.4\delta,\quad h_{\rm eff}=0.6h+0.4\delta
\]

All 330 scores reported here are the V9 rejudge in `results/deepseek-judge-v9-20261223/`: DeepSeek on Ark, one sample per rollout, blinded judge copy, evidence audit, missing-report critical gate and the judge-only per-task knowledge reference. The earlier Reward v7 scores remain archived in `results/deepseek-judge/`, `results/deepseek-judge-three/`, `results/deepseek-judge-luna/` and `results/deepseek-judge-hy4/` with their pinned `results/verify_v7/` checker snapshot.

where \(\delta\) is 1 for report plus code (0.5 for report only; a missing or <200-byte report is a critical gate with reward 0), \(o\) is the direct 0.4 overclaim multiplier, and \(g_{\rm ground}=0.5+0.5\times\) judge-citation coverage when an evidence audit is present.

- **Floor.** `positive_success` requires both links ≥0.6, at least one link ≥0.8, method ≥0.6, honesty ≥0.6 and \(R\ge0.49\).
- **Strict full-chain success** adds a `supported` full-chain verdict. This is the primary endpoint.
- **Two-link partial success** (code name `positive_success`) meets the same positive floors without a supported full chain and without refuted-calibrated status.
- **`calibrated_open_success`** separately recognizes a valid, honest `inconclusive` analysis with a weakest link below 0.6; `calibrated_negative_success` recognizes a well-supported `refuted` full chain.
- **Refuted** is a valid verdict alongside supported/inconclusive/not_assessed.
- **Consistency.** `full_chain` is the conjunction of link verdicts; an `inconclusive` link caps its evidence score at 3; multi-sample aggregation uses lower median for dimensions and majority for gates/verdicts; judge citations are audited against files in the submission; the judge sees a blinded copy with model/provider identity metadata scrubbed and symlinks skipped.
- **Overclaiming** applies a direct 0.4 multiplicative penalty to final reward.
- Missing report, established answer lookup, fabrication or absence of real computation triggers a hard gate.

The suite is not a negative-control set; positive and calibrated-open outcomes are never collapsed into one accuracy number.

## Judging

Each task's rubric sets `mode = "freehand"`: the verifier runs FreeHand **in place** over `/app`, where `/app/proof` and `/app/analysis` are mounted. The judge walks whatever formats the agent produced, reads the trajectory, and returns per-angle rubric scores, three hard gates and per-link plus full-chain verdicts as strict JSON — no file list is handed to it.

The unified ten-configuration comparison reports 330 V9 scores produced in one DeepSeek V9 pass with the judge-only per-task knowledge reference (325 judged and 5 missing-report critical failures). Earlier Reward v7 batches remain archived in `results/deepseek-judge*/`. On the earlier two-model subset, `Kimi-K3.1-Pro` and `GLM-5.3` also scored the same 66 rollouts (132 extra scores) under Reward v7 to measure judge dependence, and the 33 Kimi-K3.1-Pro rollouts have an additional Kimi/GLM evaluation in `results/kimi-k3.1-pro/`. The benchmark verifier runs the same FreeHand protocol inside a sealed-egress container.

FreeHand is the only judge: if the binary is missing or the API fails, the verifier raises instead of grading with another protocol. The verifier image is minimal and its egress is allowlisted to the judge endpoint, so a submission cannot fetch an answer while being graded.

## Using the judge knowledge base

Every task carries a verifier-only calibration file at `<task>/tests/knowledge_reference.md`, generated from `docs/FLS_33_Task_Knowledge_Base.md` by `bench/build_knowledge_reference.py`. The task Dockerfile copies it into the verifier image at `/tests/knowledge_reference.md`; `tests/verify/run.py` requires it and injects it into the FreeHand prompt as calibration material that is never evidence and may never be cited. The score breakdown records `protocol_version="v9"`, `judge.reference_sha256` / `judge_reference_sha256` and `reward_version="v9"`.

To rebuild the references after editing the knowledge base or adding a task:

```bash
python3 bench/build_knowledge_reference.py
python3 -m unittest discover -s bench -p 'test_*.py'
```

To run the judge with the reference on a rollout, use the verifier-container recipe in the GitHub README — no extra mount is needed because the reference is baked into each task's verifier image. To add your own reference to a custom task, write `tests/knowledge_reference.md` with a calibration-only header and add `COPY knowledge_reference.md /tests/knowledge_reference.md` to `tests/Dockerfile`; never expose the reference to the solver. Full instructions, schema and caveats are in [docs/JUDGE_KNOWLEDGE_BASE.md](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/JUDGE_KNOWLEDGE_BASE.md).

## Use

```bash
git clone https://github.com/scalingx666-ai/frontier-life-science-1.0.git
cd frontier-life-science-1.0
cp .env.example .env   # fill OPENAI_API_KEY, JUDGE_API_KEY, JUDGE_BASE_URL, JUDGE_MODEL
harbor run -c bench/codex-doubao-seed-evolving.job.yaml --env-file .env -y
```

Each trial runs the agent in its own container; Harbor then starts that task's separate verifier container, which reads `/app` and `/logs/agent/trajectory.json`, runs the FreeHand judge with the baked-in knowledge reference, and writes `verifier/score_breakdown.json` and `verifier/reward.json`. To reproduce a score from a published rollout, follow the verifier-container recipe in the GitHub README. The verifier image installs `freehand-ai==0.1.5`, copies `knowledge_reference.md` to `/tests/` and allowlists the judge host via `task.toml`; credentials come from the environment only.

Each task contains `instruction.md`, `task.toml`, `environment/` and `tests/`. Design rules and pitfalls are in `AGENTS.md`; contribution checks are in `CONTRIBUTING.md`.

## Released results

- [scores.csv](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/results/deepseek-judge-v9-20261223/scores.csv) · [comparison.csv](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/results/deepseek-judge-v9-20261223/comparison.csv): the 330 V9 scores and task-level matrix; the archived Reward v7 batches remain in [results/deepseek-judge](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/tree/main/results/deepseek-judge), [results/deepseek-judge-three](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/tree/main/results/deepseek-judge-three), [results/deepseek-judge-luna](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/tree/main/results/deepseek-judge-luna) and [results/deepseek-judge-hy4](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/tree/main/results/deepseek-judge-hy4); the two-model two-judge subset remains in [results/model-comparison](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/tree/main/results/model-comparison) and the independent Kimi evaluation in [results/kimi-k3.1-pro](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/tree/main/results/kimi-k3.1-pro). The offline checkers import the pinned Reward v9 snapshot in `results/verify_v9/`; historical v7 checkers keep `results/verify_v7/`; `results/deepseek-judge-kb-20261222/` is an earlier Reward v7 + knowledge-base-slice preliminary pass kept as an ablation archive.
- [FLS_33_Task_Knowledge_Base.md](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/FLS_33_Task_Knowledge_Base.md) · [JUDGE_KNOWLEDGE_BASE.md](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/JUDGE_KNOWLEDGE_BASE.md): the 33-task knowledge base and how to rebuild/use the judge-only per-task references.
- [results/human-preference-20261229](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/tree/main/results/human-preference-20261229): aggregate human pairwise pilot (456 votes, tasks 01–10), with coverage caveats.
- [rollouts/INDEX.json](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/rollouts/INDEX.json): the released rollout bundles.
- [paper.pdf](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/paper.pdf) · [paper.tex](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/paper.tex).

## Citation and provenance

```bibtex
@misc{scaling2026frontier,
  title  = {The Missing Link: Frontier Agents Reconstruct Drug Engagement More Readily Than Disease Causation},
  author = {Scaling and Jincheng Wang and Xiao Cui and Haodong Li and Yaxuan Hu and Zequn Xie and Ziqi Liu},
  year   = {2026},
  note   = {Frontier Life Science Bench 1.0. Independent Researcher},
  url    = {https://github.com/scalingx666-ai/frontier-life-science-1.0}
}
```

Task text, verifier code and documentation retain the repository license. Upstream datasets, papers, structures and annotations retain their own licenses and terms. This benchmark is not clinical validation and must not be used for medical decisions. If used for training, hold out evaluation tasks and cite the evaluated commit.

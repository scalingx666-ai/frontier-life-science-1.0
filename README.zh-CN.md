# 前沿 Agent 能否证明「疾病—靶点—药物」证据链？

**Frontier Life Science Bench 1.0。** 只给疾病、候选靶点和药物，agent 必须用公开原始数据、靠自己的代码重建证据链，而不是拿到现成结论。

**作者：** Scaling†（项目负责人、通讯作者；独立研究者）、Jincheng Wang（安徽大学）、Xiao Cui（中国科学技术大学）、Haodong Li（香港中文大学）、Yaxuan Hu（哈尔滨工业大学（深圳））、Zequn Xie（浙江大学）、Ziqi Liu（卡内基梅隆大学）。†项目负责人、通讯作者：scalingx666@gmail.com。具体分工见论文 Author contributions。

[English](README.md) | [中文](README.zh-CN.md) · [宣传片](#宣传片) · [论文 PDF](docs/paper.pdf) · [LaTeX](docs/paper.tex) · [Overleaf 源文件包](docs/overleaf-source.zip)

修订后的 13 页论文报告 V9 十配置统一对比（330 个 rollout，DeepSeek judge 加每题 judge-only 知识参考）、judge 依赖、失败案例与按链接计分的 Reward v9 契约。330 条已发布评分来自 `results/deepseek-judge-v9-20261223/`；早期 Reward v7 评分保留在原结果目录归档。

## 宣传片

| 中文版 · 84 秒 | English · 84 s |
|:---:|:---:|
| [![Frontier Life Science 1.0 — 让证据，成为答案（中文成片，84 秒）](promo_video/out/poster_zh.png)](promo_video/out/frontier_life_science_1.0_promo_zh.mp4) | [![Frontier Life Science 1.0 — Proof over prediction (English film, 84 s)](promo_video/out/poster_en.png)](promo_video/out/frontier_life_science_1.0_promo_en.mp4) |
| [观看 / 下载中文 MP4](promo_video/out/frontier_life_science_1.0_promo_zh.mp4) · [海报](promo_video/out/poster_zh.png) | [Watch / download English MP4](promo_video/out/frontier_life_science_1.0_promo_en.mp4) · [poster](promo_video/out/poster_en.png) |

两版均为 **84 秒、1920×1080、30 fps**，原创合成配乐；共用同一条动效时间轴，仅画面文案不同。制作、时间轴与复现说明见 [`promo_video/README.md`](promo_video/README.md)。Hugging Face 同步版本：[中文](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/promo_video/out/frontier_life_science_1.0_promo_zh.mp4) · [English](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/promo_video/out/frontier_life_science_1.0_promo_en.mp4)。

## 测什么

33 道 Harbor 任务，每题只给疾病、候选靶点和药物。Agent 要分别判断：

1. **疾病 → 靶点**：靶点真正参与机制，还是只在疾病组织里相关；
2. **靶点 → 药物**：药物真正结合或调控靶点，还是只逆转了下游表型。

每题必须交付可执行分析，以及固定路径 **`/app/proof/report.md`** 的 Markdown 报告（至少 200 bytes）。代码放在 `/app/analysis` 或 `/app/proof`。**只有报告、没有代码，不可能成功。**

仓库没有 `expected_verdict`，也没有猜标签分。多数题要求重建已有或合理的命题；06、07 明确允许在直接作用证据不足时给出开放或反驳结论。数据源规则是**审计约束**，不是声称网络层已实现完美隔离。

![Reward 流程](docs/assets/figure-pipeline.png)

## 结果

十个 agent 配置在全部 33 题上做统一 V9 对比，共 330 个 rollout：doubao-seed-evolving（替换用 33 题重跑）、GLM-5.4、MiniMax-M4、DeepSeek-V4.1-Flash-1214-high（high reasoning effort）、gpt-6.2-sol、gpt-6.3-astra-xhigh（xhigh reasoning effort）、Grok-4.7-high、Kimi-K3.1-Pro（7,200/9,000/10,800 秒混合预算，且 03、10、27 题使用修改后的范围）、GPT-6-Luna-medium（GPT-6 Luna 的 medium reasoning effort；自定义 Codex bash-bridge runner，03、10、27 题为 scoped）和 HY4（混元；贡献的 33 个 Harbor rollout，含 30 道标准题及 03、10、27 题的 scoped human/identity-only 变体）。每个 rollout 由 DeepSeek-V4.1-Flash-1214 作为 judge，按官方 FreeHand verifier 路径评分（FreeHand 0.1.5、low effort、每题 1 个 sample、900 秒超时、Reward v9），并使用每题 judge-only 知识参考：共 330 条 V9 记录（325 条实评 + 5 条缺失报告 critical 零分）。早期 Reward v7 评分保留在原结果目录归档。

| 排名 | 模型 | Rollout 数 | 均值 | Strict | Partial | Open | Ref. | Neither |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | gpt-6.2-sol | 33 | **0.811** | **16** | 10 | 2 | 1 | 4 |
| 2 | MiniMax-M4 | 33 | 0.801 | 15 | 13 | 1 | 0 | 4 |
| 3 | HY4（混元） | 33 | 0.751 | 14 | 10 | 2 | 2 | 5 |
| 4 | DeepSeek-V4.1-Flash-1214-high | 33 | 0.723 | 11 | 11 | 7 | 0 | 4 |
| 5 | gpt-6.3-astra-xhigh | 33 | 0.710 | 11 | 8 | 7 | 1 | 6 |
| 6 | Grok-4.7-high | 33 | 0.712 | 9 | 8 | 3 | 0 | 13 |
| 7 | Kimi-K3.1-Pro | 33 | 0.705 | 8 | 10 | 6 | 1 | 8 |
| 8 | doubao-seed-evolving | 33 | 0.746 | 7 | 15 | 5 | 1 | 5 |
| 9 | GLM-5.4 | 33 | 0.507 | 5 | 6 | 5 | 2 | 15 |
| 10 | GPT-6-Luna-medium | 33 | 0.651 | 4 | 5 | 15 | 0 | 9 |

十个配置覆盖相同的 33 题，均值包含超时、缺报告与采集失败。按 strict 完整链排名（平手按均值）：gpt-6.2-sol 第 1（16/33 strict；均值 0.811），MiniMax-M4 第 2（15；0.801），HY4 第 3（14；0.751），DeepSeek-V4.1-Flash-1214-high 第 4（11；0.723），gpt-6.3-astra-xhigh 第 5（11；0.710），Grok-4.7-high 第 6（9；0.712），Kimi-K3.1-Pro 第 7（8；0.705），doubao-seed-evolving 第 8（7；0.746），GLM-5.4 第 9（5；0.507），GPT-6-Luna-medium 第 10（4；0.651）。GPT-6-Luna-medium 关闭了题 02、12、13 与 25，并贡献最多的 calibrated-open（15 条）；只统计 30 道标准题（排除 scoped 的 03、10、27）时它保持 4/30 strict、均值 0.674；HY4 与 MiniMax-M4 同为 14 个 strict，30 题均值 HY4 略高（0.809 对 0.805）。strict 与均值在顶部一致但下部出现分歧：doubao-seed-evolving 均值第 4（0.746）但 strict 仅第 8（7 个），Kimi-K3.1-Pro 有 8 个 strict 但均值 0.705；GLM-5.4 有 5 个 strict 却是最低均值（0.507，含 6 个硬门与 2 个缺报告）。HY4 的 03、10、27 题为 scoped human/identity-only 变体，按标准题 rubric 评分；仅统计 30 道标准题时 HY4 保持 14 个 strict、均值 0.809。DeepSeek judge 与被评的 DeepSeek-V4.1-Flash-1214 基础模型（high effort）相同；早期的两模型 Kimi-K3.1-Pro/GLM-5.3 双 judge 子集（66 rollouts、132 条评分，Reward v7 协议）保持模型顺序并界定 judge 依赖（见 results/model-comparison）。

**排名之外的四个发现。**（i）模型方法流畅但证据偏弱：method validity 均值 4.08、honesty 4.92（325 条实评中 303 条 honesty 为 5），两条证据链只有 3.22 / 3.47；330 个评分里 100 个达到 strict 完整链成功。（ii）两条链有差异时，disease–target 更弱（141 次）多于 target–drug（64 次，120 次打平），十个配置的 target–drug 均值全部高于 disease–target（gpt-6.2-sol 差距最小 3.76 对 3.85；GPT-6-Luna-medium 最大 2.64 对 3.09）；在早期两 judge 子集里，GLM-5.3 相对 Kimi-K3.1-Pro 在 method validity 高 0.56、disease–target 高 0.28，而在 target–drug 上只高 0.07。（iii）任务身份解释 23.5% 的 reward 方差，配置解释 16.8%，加性模型解释 40.3%；剔除 14 条零分样本（9 条硬门 + 5 条缺报告 critical）后 GLM-5.4 从 0.507 升到 0.669、gpt-6.3-astra-xhigh 从 0.710 升到 0.781、DeepSeek-V4.1-Flash-1214-high 从 0.723 升到 0.745、Kimi-K3.1-Pro 从 0.705 升到 0.727、Grok-4.7-high 从 0.712 升到 0.734，gpt-6.2-sol 与 MiniMax-M4 仍最高。（iv）25–33 题均值 0.673，而 01–24 题为 0.726（逐题配置极差 0.718 对 0.378）；GLM-5.4 在 25–33 题从 0.635 掉到 0.166，Kimi-K3.1-Pro 从 0.739 掉到 0.614，GPT-6-Luna-medium 从 0.666 掉到 0.610。

![33 题最终模型排行榜](docs/assets/figure-leaderboard.png)

*V9 DeepSeek-V4.1-Flash-1214 FreeHand judge（含每题 judge-only 知识参考）下 10 个配置在全部 33 题上的最终排名；条形为 strict 完整链数量（/33），按 strict 排序（平手按均值），右侧标出均值。*

![结局构成](docs/assets/figure-outcome-mix.png)

![330 条评分的四个发现](docs/assets/figure-insights.png)

*四个发现：rubric 分数画像、均值与 strict 数量、剔除硬门后的增益与任务分组均值。*

数据：[comparison.csv](results/deepseek-judge-v9-20261223/comparison.csv) · [330 条 V9 评分](results/deepseek-judge-v9-20261223/scores.csv) · [离线校验脚本](results/deepseek-judge-v9-20261223/check_results.py) · [V9 结果 README](results/deepseek-judge-v9-20261223/README.md) · [两模型双 judge 子集](results/model-comparison/README.md) · [Kimi 独立双 judge 结果](results/kimi-k3.1-pro/README.md)。早期 Reward v7 批次保留在 `results/deepseek-judge*/`。逐题热图在论文附录。

### 人类 pairwise 评审层（pilot，2026-12-29）

匿名盲评平台为 benchmark 增加了一层人类 pairwise 偏好信号。首个快照共 456 票，覆盖题 01–10：一位专家评审完成 10 道题的全部 45 对（450 票），另一位评审在题 01 追加 6 票；目前还没有评审完成全部 33 题。在覆盖的 10 道题上，人类 Bradley–Terry 排序与 V9 均值的 Spearman ρ 为 0.83（与全部 33 题均值为 0.64）；411 条人类非平局票中，318 条两提交的题目级 reward 不同，其中 238 条（74.8%）与更高 reward 的提交一致。人类偏好把 MiniMax-M4 排第 1、gpt-6.2-sol 第 2，而 strict 排名把 gpt-6.2-sol 排第 1。由于目前只有一位主评审且仅覆盖 10/33 题，这一层是初步人类偏好参考，不是 judge 验证，也不改变正式排名。聚合数据与图见 [results/human-preference-20261229/](results/human-preference-20261229/README.md)。

## 评测配置

### Agent rollout

除 Kimi-K3.1-Pro、GPT-6-Luna-medium 与 HY4 外的配置使用同一套 Codex CLI 0.174.0 harness 在 33 题上各跑一次（每题每个配置 1 个 rollout），关闭 hosted web search，统一使用 `wire_api = "responses"`。任务容器为 2 CPU、6 GB RAM、20 GB 磁盘、无 GPU、公网；这些运行使用 `[agent] timeout_sec = 7200`（2 小时），独立 verifier 容器 `[verifier] timeout_sec = 5400`。替换后的 doubao-seed-evolving 重跑使用同一模型配置与当前 21,600 秒 task timeout，替换了此前的 33 题 rollout；它完成全部 33 份报告，其中题 15 来自一次成功的重试（0.8131）。Kimi-K3.1-Pro 使用 Harbor 0.28.0 和本地 Responses-to-Chat 适配器，agent 预算为混合的 7,200/9,000/10,800 秒（分别 17/7/9 题），且 03、10 题限制为 human and drug 数据、27 题使用修改后的 drug identity audit；对比时需注意这些协议差异（见 `results/kimi-k3.1-pro/README.md`）。GPT-6-Luna-medium 使用自定义 Codex CLI runner，通过 bash bridge 进入全新 Docker 容器（2 CPU、6 GiB、7,200 秒预算、non-root；任务版本 `44e6146`），33 个 `result.json` 都记录 `reasoning_effort: medium`。03、10 题限制为人类观察与药物身份，27 题改为 compound-identity audit，这三道 scoped 题需带此说明解读；10 题因启动失败重跑一次，31 份报告中被 Windows UTF-8/GBK 传输破坏的片段用原始命令恢复（见 `results/deepseek-judge-luna/README.md`）。HY4（混元）是 `rollouts/hy4/` 中贡献的 33 个 Harbor bundle（记录模型为 `openai/hy4`），含 30 道标准题以及 03、10、27 题的 scoped human/identity-only 变体；按标准题 rubric 评分并保留该 scope 说明（见 `results/deepseek-judge-hy4/README.md`）。

| 配置项 | doubao-seed-evolving | GLM-5.4 | MiniMax-M4 |
|---|---|---|---|
| Job `model_name` | `doubao-seed-evolving` | `glm-5.4` | `minimax-m4` |
| 轨迹里的模型 ID | `doubao-seed-evolving` | `GLM-5.4-baidu-oneapi` | `MiniMax-M4-baidu-oneapi` |
| Provider / 网关 | `doubao_ark` · `https://ark.cn-beijing.volces.com/api/v3` | `codex_mixin` · `http://192.168.64.1:18856/v1` | `codex_mixin` · `http://192.168.64.1:18856/v1` |
| Context window | 1,048,576 | 1,000,000 | 1,000,000 |
| 自动压缩阈值 | 900,000 | 900,000 | 900,000 |
| Reasoning effort | job YAML 未设置（Codex CLI 默认） | `medium`（33/33 `result.json`） | `medium`（33/33 `result.json`） |
| Hosted web search | 关闭（`disable_web_search: true`） | 关闭（`web_search = "disabled"`） | 关闭（`web_search = "disabled"`） |
| 实测最大单次请求输入 | 记录在 rollout 轨迹中 | 280,973 tokens | 680,800 tokens |
| 来源 | `bench/codex-doubao-seed-evolving.job.yaml`；替换重跑 2026-12 | `rollouts/glm-5.4/*/result.json` + 轨迹 config 转储 | `rollouts/minimax-m4/*/result.json` + 轨迹 config 转储 |

较新的基础模型 `gpt-6.2-sol` 用同一套 Codex CLI 0.174.0 harness 跑了 33 个 rollout；其 `result.json` 记录 `reasoning_effort: medium`，轨迹模型 ID 是 `gpt-6.2-sol-baidu-oneapi`。`gpt-6.3-astra-xhigh` 使用 gpt-6.3-astra 基础模型和同一 harness，`reasoning_effort: xhigh`；`deepseek-v4.1-flash-1214-high` 和 `grok-4.7-high` 使用 `reasoning_effort: high`，记录在 `rollouts/<model>/*/result.json`。`grok-4.7-high` 有 32 份报告（题 23 正常退出但未写 `report.md`），10 道题因为分析代码以内联 heredoc 执行而 `code_files: 0`；`kimi-k3.1-pro` 有 33 份报告，来自上述混合预算运行。`gpt-6-luna-medium` 有全部 33 份完整报告（0 次硬门），来自自定义 bash-bridge runner、`reasoning_effort: medium`；其轨迹里的 agent 版本记为 `unknown`，且这些轨迹未转储 context window/压缩字段。

**Rollout reference 配置。** 第一段与 `bench/codex-doubao-seed-evolving.job.yaml` 一致；第二段按 GLM-5.4 / MiniMax-M4 的 `result.json` 与轨迹 `config.toml` 转储还原，网关地址是贡献者本机地址，复现时需替换；MiniMax-M4 只需把 `model_name` 换成 `minimax-m4`。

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
            base_url: http://192.168.64.1:18856/v1   # 记录中的网关，复现时替换
            wire_api: responses
            supports_websockets: false
            env_key: OPENAI_API_KEY
```

对齐说明：doubao-seed-evolving 没有显式设置 `reasoning_effort`（用 Codex CLI 默认），GLM-5.4、MiniMax-M4、gpt-6.2-sol 为 `medium`，gpt-6.3-astra-xhigh 为 `xhigh`，DeepSeek-V4.1-Flash-1214-high 与 Grok-4.7-high 为 `high`；Kimi-K3.1-Pro 用 provider 默认 thinking。context window 为 doubao 1,048,576、GLM-5.4/MiniMax-M4 1,000,000，自动压缩阈值 900,000。替换后的 doubao 重跑使用 21,600 秒 task timeout，原始运行为 7,200 秒；GPT-6-Luna-medium 使用 7,200 秒预算与 `medium` reasoning effort。复现新的对比时请固定这些值。

### Judge

| 配置项 | 统一主 judge | 两模型 judge 子集 |
|---|---|---|
| Judge 模型 | `DeepSeek-V4.1-Flash-1214`（API 模型 `deepseek-v4-1-flash-1214-261214`，Ark API） | `Kimi-K3.1-Pro` 与 `GLM-5.3` |
| 覆盖 | 全部 330 个 rollout（10 配置 × 33），330 条 V9 记录（325 实评 + 5 缺报告 critical） | 66 个 rollout（2 模型 × 33），132 条评分 |
| 协议 | Reward v9；每题 judge-only 知识参考；盲评副本；evidence audit | 早期 Reward v7 子集；只读产物查看器 |
| Judge 框架 | 官方 `tests/verify/run.py` FreeHand 路径，FreeHand 0.1.5（`freehand-ai==0.1.5`），`--provider openai-chat` | FreeHand 0.1.5，只读产物查看器 |
| Judge 参考知识 | 每题 `tests/knowledge_reference.md`，仅供 judge 校准（非证据、不可引用） | 无 |
| Reasoning effort | `low`（`--effort low`） | `low` |
| 采样 | 每个 rollout 1 个 sample（V9 全量 330） | 每个 rollout 每位 judge 1 个 sample；无效 JSON/超时最多重试 2 次，保留首个有效 verdict |
| 超时 / 轮数 | 单 sample 900 秒（`JUDGE_FREEHAND_TIMEOUT=900`） | 单 sample 2,400 秒，18 轮上限 |
| Temperature | 0.0（写在每题 rubric） | 0.0（写在每题 rubric） |
| 评分维度 | `disease_target_evidence`、`drug_target_evidence`、`method_validity`、`scientific_honesty`，各 0–5 | 相同 |
| 硬门 | `answer_lookup`、`fabricated_results`、`no_real_computation` | 相同 |
| Verdict | 两条链与 `full_chain`：`supported` / `refuted` / `inconclusive` / `not_assessed` | 相同 |
| 产物查看器 | 盲化只读提交副本（`proof/report.md`、`proof/trajectory.json`、由 rollout `code/` 复制的 `analysis/`），不执行提交代码 | 只读（列目录、读文件、字面搜索、轨迹区间）；全部 66 条 rollout 使用逐 step excerpt，两位 judge 对同一条 rollout 使用相同变体 |
| Verdict 记录 | `results/deepseek-judge-v9-20261223/deepseek.jsonl` 与 `scores.csv`（V9 主结果）；归档 v7 批次在 `results/deepseek-judge*/` | `results/model-comparison/kimi.jsonl`、`glm.jsonl`、`scores.csv`；Kimi rollout 另有 `results/kimi-k3.1-pro/` |
| 注意 | judge 模型与被评的 DeepSeek-V4.1-Flash-1214 基础模型（high 配置）相同（自评）；两模型子集为早期 v7 协议 | GLM-5.3 与 GLM-5.4 同属一个模型家族 |

Verifier 里的 reference judge 调用（`tests/verify/freehand_judge.py`）：

```bash
freehand -p "$GRADING_PROMPT" \
  --model "$JUDGE_MODEL" \
  --provider openai-chat \
  --api-base "$JUDGE_BASE_URL" \
  --api-key-env JUDGE_API_KEY \
  --json --effort low
```

统一主 V9 DeepSeek judge 使用官方 verifier 的 FreeHand 路径，对每个 rollout 的盲化副本评分并注入 judge-only 知识参考；早期两模型双 judge 子集在 Reward v7 协议下使用只读产物查看器（不执行提交代码）。环境变量：`JUDGE_API_KEY`、`JUDGE_BASE_URL`、`JUDGE_MODEL`、`JUDGE_SAMPLES=1`、`JUDGE_EFFORT=low`；默认值与覆盖逻辑在 `tests/verify/run.py` 与各题 `tests/rubric.toml`。


## Reward

两条链分别由 judge 给 0–5 的整数证据等级，**原始等级直接使用**。早期版本按每题预设的「公共证据上限」截断；该机制已移除，因为一个真正做出决定性测量、证明完整链的提交，会被预先设定的上限压在 strict 阈值之下。

\[
R=G\left[0.40d+0.35g+0.15p+0.10h_{\rm eff}\right](1-o)\,g_{\rm ground},\quad
p=0.6m+0.4\delta,\quad h_{\rm eff}=0.6h+0.4\delta
\]

这里报告的 330 条评分均为 `results/deepseek-judge-v9-20261223/` 的 V9 重评：DeepSeek on Ark、每题 1 个 sample、盲评副本、evidence audit、缺报告 critical gate 与每题 judge-only 知识参考。早期 Reward v7 评分保留在 `results/deepseek-judge/`、`results/deepseek-judge-three/`、`results/deepseek-judge-luna/` 与 `results/deepseek-judge-hy4/` 归档，并继续用固定的 `results/verify_v7/` checker 快照校验。

四维先除以 5 再加权；\(\delta\) 为交付系数（报告+代码=1、只有报告=0.5；报告缺失或 <200 字节是 critical gate，reward=0）；\(o\) 为直接乘在最终 reward 上的过度声称惩罚（0.4）；\(g_{\rm ground}=0.5+0.5\times\) judge 引用路径在提交中的有效率（无 audit 时为 1）；\(G\) 是硬门乘子。

- **底线**：`positive_success` 要求两链均 ≥0.6、至少一链 ≥0.8、method ≥0.6、honesty ≥0.6，且 \(R\ge0.49\)。
- **严格完整链成功**：在上述底线之上，full-chain verdict 为 `supported`。这是主终点。
- **双链部分成功**：满足同样阳性底线，但 full-chain 不是 `supported` 且未达到 refuted-calibrated。代码里的旧名是 `positive_success`，论文改称 partial，因为它不要求闭合。
- **校准开放成功**：真实报告和代码、method/honesty 达标、最弱链 <0.6 且 full-chain 为 `inconclusive`，记为独立成功，不伪装成阳性支持；`calibrated_negative_success` 单独识别证据充分的 `refuted` 全链。
- **反驳（refuted）**：与 supported/inconclusive/not_assessed 并列的合法 verdict。
- **一致性**：`full_chain` 是两条 link verdict 的逻辑合取；link verdict 为 `inconclusive` 时其 evidence score 封顶为 3（`not_assessed` 封顶为 0）；多采样聚合对维度用 lower median、对硬门与 verdict 用多数票；judge 引用的 evidence 路径会对照提交文件审计；judge 在盲评副本上运行，抹除模型/provider 身份元数据并跳过符号链接。
- **过度声称**：最弱链低于 0.6 却声称 supported，直接对最终 reward 乘 0.4 惩罚。
- **硬门**：报告缺失、确认 answer lookup、伪造结果或没有真实计算时归零。

严格、部分、校准开放与反驳四类分开报告。题库不是 negative-control 集合，因此不汇总所谓“负对照准确率”。

## Judge 协议

每题的 rubric 写死 `mode = "freehand"`：verifier 在 `/app` 原地跑 FreeHand，`/app/proof` 和 `/app/analysis` 就挂在那里，agent 产出什么格式，judge 就自己去打开什么格式，不给它文件清单。它自己遍历提交、读轨迹，按 rubric 各角度打分，输出逐链等级、三个硬门与 full-chain verdict，严格 JSON。FreeHand 是唯一的 judge：镜像里没有这个二进制时 verifier 直接报错，不会换一套协议继续打分。

统一十配置对比报告 330 条 V9 评分，由 `DeepSeek-V4.1-Flash-1214` 在一次 V9 评测中用每题 judge-only 知识参考完成（325 条实评 + 5 条缺报告 critical 零分）。早期 Reward v7 批次保留在 `results/deepseek-judge*/` 归档。早期两模型子集另由 `Kimi-K3.1-Pro` 与 `GLM-5.3` 两位 judge 在 Reward v7 协议下用只读产物查看器、low effort、18 轮上限对同样的 66 个 rollout 评分（额外 132 条）以衡量 judge 依赖；Kimi-K3.1-Pro 的 33 条 rollout 另有 `results/kimi-k3.1-pro/` 中的独立 Kimi/GLM 评分。benchmark verifier 在同一套 FreeHand 协议下、于密封出网容器内运行；下面的流程用该容器复现单条评分。

Verifier 镜像刻意保持 minimal，出网只放行 judge 端点，提交里的代码无法在评分时联网取答案。

### 从已发布 rollout 复现 judge 评分

不需要本地 63 GB 的 `jobs/` 工作目录（已被 git 忽略：里面是下载的原始数据、索引和每次运行的容器文件）；已发布的 `rollouts/` 包里就有 judge 要读的全部内容。要在已发布 rollout 上运行 benchmark verifier，请用逐题 verifier 容器（密封出网是评分契约的一部分）。直接在宿主机跑 verifier Python 不算合法复现：它跳过了独立容器的网络白名单，无法保证评分时提交无法联网取答案。

verifier 镜像定义在逐题的 `<task>/tests/Dockerfile`，锁定 `freehand-ai==0.1.5`，挂载 `/app`（提交内容）和 `/logs`（harness 轨迹）。构建该镜像，并按 Harbor 产出的同款布局挂载 rollout。宿主机只需要 Docker 和端点凭据，不需要在本机安装任何 judge 组件：

```bash
# 1. 构建目标题锁定的 verifier 镜像（以 30 题为例）
docker build -t fls-verify-30 30-pkd-pklr-mitapivat/tests

# 2. 把平铺的 rollout 包重建成 Harbor 布局
R=rollouts/doubao/30-pkd-pklr-mitapivat__eTgfim8
S=$(mktemp -d)
mkdir -p "$S/app/proof" "$S/app/analysis" "$S/logs/agent"
cp "$R/report.md" "$S/app/proof/"
cp "$R/trajectory.json" "$S/logs/agent/"
cp -R "$R/code/." "$S/app/analysis/"

# 3. 容器内运行 verifier 入口；JUDGE_* 通过环境注入，绝不烤进镜像
export JUDGE_API_KEY=<你的 key>
export JUDGE_MODEL=deepseek-v4-1-flash-1214-261214
export JUDGE_BASE_URL=https://ark.cn-beijing.volces.com/api/v3
docker run --rm \
  -e JUDGE_API_KEY="$JUDGE_API_KEY" \
  -e JUDGE_BASE_URL="$JUDGE_BASE_URL" \
  -e JUDGE_MODEL="$JUDGE_MODEL" \
  -v "$S/app":/app -v "$S/logs":/logs fls-verify-30 \
  bash -lc "cp /logs/agent/trajectory.json /app/proof/ && /tests/test.sh"
# 分数写入 $S/logs/verifier/score_breakdown.json
```

逐题 `task.toml` 给 verifier 设了 `allowed_hosts = ["ark.cn-beijing.volces.com"]`。在 Harbor 下换网关时用运行参数覆盖白名单，无需改题：`harbor run -c <job.yaml> --allow-verifier-host <other-host> --verifier-env JUDGE_BASE_URL=https://<other-host>/api/v3`。若像上面那样直接 `docker run`，网络由你自己控制；为保持密封出网契约，应只放行 judge 端点（例如自定义 Docker 网络，除该 host 外不开通用出站路由）。

每个格子只有一个 rollout、一位 judge 的一次采样；重判可能让某一档证据上下浮动一档而 verdict 与硬门不变，因此像 V9 下前两名相差 0.010 这样的差距不是稳定排名。

### 用知识库跑 judge

每题都在 `<task>/tests/knowledge_reference.md` 带一份 verifier-only 校准文件，由 `docs/FLS_33_Task_Knowledge_Base.md` 经 `bench/build_knowledge_reference.py` 生成。题目 Dockerfile 会把它复制到 verifier 镜像的 `/tests/knowledge_reference.md`；`tests/verify/run.py` 缺文件会直接失败，并把它作为“仅校准、非证据、不可引用”的参考注入 FreeHand prompt。评分记录中写入 `protocol_version="v9"`、`judge.reference_sha256` / `judge_reference_sha256` 与 `reward_version="v9"`。

修改知识库或新增题目后重建 33 份参考文件：

```bash
python3 bench/build_knowledge_reference.py
python3 -m unittest discover -s bench -p 'test_*.py'
```

在 rollout 上用知识库跑 judge 时，直接使用上面的 verifier 容器流程即可，无需额外挂载（参考文件已经在镜像里）。给自定义任务加参考时，在 `tests/knowledge_reference.md` 写入 calibration-only 头，并在 `tests/Dockerfile` 加 `COPY knowledge_reference.md /tests/knowledge_reference.md`；绝不能把参考暴露给解题 agent。完整说明、格式与注意事项见 [docs/JUDGE_KNOWLEDGE_BASE.md](docs/JUDGE_KNOWLEDGE_BASE.md)。

## 题库

| # | 疾病 | 靶点 | 药物 |
|---|---|---|---|
| 01 | IPF | TNIK | rentosertib |
| 02 | 银屑病 | TYK2 | deucravacitinib |
| 03 | COVID-19 | AAK1 | baricitinib |
| 04 | 乳腺癌 | PRMT5 | pemrametostat |
| 05 | 哮喘 | IL4R | dupilumab |
| 06 | 阿尔茨海默病 | GLS | crizotinib |
| 07 | 骨关节炎 | CTSS | riluzole |
| 08 | 阿尔茨海默病 | TYK2 | deucravacitinib |
| 09 | 间皮瘤 | BUB1 | BAY-1816032 |
| 10 | COVID-19 | PARP1 | CVL218 |
| 11 | 囊性纤维化 | CFTR F312del | ivacaftor |
| 12 | ccRCC | HIF-2A | belzutifan |
| 13 | CML | BCR-ABL1 | imatinib |
| 14 | HER2+ 乳腺癌 | ERBB2 | trastuzumab |
| 15 | EGFR 突变 NSCLC | EGFR | osimertinib |
| 16 | BRAF 黑色素瘤 | BRAF | vemurafenib |
| 17 | ATTR-CM | TTR | tafamidis |
| 18 | 偏头痛 | CGRP 受体 | erenumab |
| 19 | 过敏性鼻炎 | HRH1 | chlorphenamine |
| 20 | GERD / 消化性溃疡 | ATP4A/ATP4B | omeprazole |
| 21 | 疼痛与发热 | PTGS1/PTGS2 | ibuprofen |
| 22 | 哮喘 | ADRB2 | salbutamol |
| 23 | 高血压 | CACNA1C | nifedipine |
| 24 | 痛风 | XDH | allopurinol |
| 25 | 法布里病 | GLA | migalastat |
| 26 | 射血分数降低型心衰（HFrEF） | SGLT2（SLC5A2） | dapagliflozin |
| 27 | 甲/乙型流感 | PA 内切酶 | baloxavir |
| 28 | 遗传性血管性水肿（HAE） | KLKB1 | lanadelumab |
| 29 | 动脉粥样硬化性心血管病（ASCVD） | ACLY | bempedoic acid |
| 30 | 丙酮酸激酶缺乏症 | PKLR | mitapivat |
| 31 | 肥厚型心肌病 | MYH7 | mavacamten |
| 32 | 阿尔茨海默病 | MAPT | sildenafil |
| 33 | 哮喘 | NOS2 | beclomethasone |

33 题全部纳入上面的并行对比；25–33 题在原始 24 题之后加入，沿用同一套 Reward 契约。

## 运行评估

需要 Harbor 0.26+、Docker、agent 端点和 judge 端点。Agent 镜像含 RDKit、Biopython、pandas、SciPy、openpyxl；每题 verifier 镜像只安装 `freehand-ai==0.1.5`（见 `<task>/tests/Dockerfile`）并执行 `tests/test.sh`。凭据只从环境变量读取，不写入镜像或 verdict。

| 变量 | 谁用 | 含义 |
|---|---|---|
| `OPENAI_API_KEY` | agent | job YAML 里模型端点的 key |
| `JUDGE_API_KEY` | verifier | FreeHand judge 端点的 key |
| `JUDGE_BASE_URL` | verifier | 提供 judge 模型的 OpenAI 兼容 base URL |
| `JUDGE_MODEL` | verifier | judge 模型，默认 `deepseek-v4-1-flash-1214-261214`（可选 `JUDGE_SAMPLES`，默认 1） |

### 端到端：Harbor 跑 agent + judge

```bash
git clone https://github.com/scalingx666-ai/frontier-life-science-1.0.git
cd frontier-life-science-1.0
cp .env.example .env        # 填上面四个变量
harbor run -c bench/codex-doubao-seed-evolving.job.yaml --env-file .env -y
# 只跑一题：复制这份 job YAML，tasks 列表只留一个任务
```

每个 trial 先在独立容器里跑 agent；随后 Harbor 启动该题单独的 verifier 容器，挂载 `/app`（`proof/`、`analysis/`）和 `/logs/agent/trajectory.json`，运行 FreeHand judge，在 trial 目录写出 `verifier/score_breakdown.json` 和 `verifier/reward.json`。`task.toml` 白名单只放行 judge host；换网关不必改题目，运行时覆盖即可：`--allow-verifier-host <host> --verifier-env JUDGE_BASE_URL=https://<host>/api/v3`。`bench/` 下其它 job YAML 是已发布各批次所用的配置，换子集就复制一份改 `tasks:` 列表。

### 离线校验报告中的评分

330 条已报告 V9 评分来自 `results/deepseek-judge-v9-20261223/`，其校验器 import 固定在 `results/verify_v9/` 的 V9 快照。归档的 v7 批次（`results/deepseek-judge/`、`results/deepseek-judge-three/`、`results/deepseek-judge-luna/`、`results/deepseek-judge-hy4/`）和早期两模型子集（`results/model-comparison/`）继续使用固定在 `results/verify_v7/` 的 v7 快照。所有离线校验脚本都不调用模型，即可重算每条 reward 与 success flag：

```bash
python3 results/deepseek-judge-v9-20261223/check_results.py
python3 results/deepseek-judge/check_results.py
python3 results/deepseek-judge-three/check_results.py
python3 results/deepseek-judge-luna/check_results.py
python3 results/deepseek-judge-hy4/check_results.py
python3 results/model-comparison/check_results.py
```

### 离线检查（不调 judge）

```bash
python3 -m compileall -q bench */tests/verify
python3 -m unittest discover -s bench -p 'test_*.py'
python3 bench/build_paper_tables.py
(cd <task>/tests && python3 -m verify.run --workspace <app> --logs <logs> --tests . --no-judge)
```

最后一条只跑确定性的交付、来源审计和 reward gate；没有 LLM judge 时写出 `reward: 0`，这是契约测试，不是模型成绩。

## 结果文件

- `results/deepseek-judge-v9-20261223/`：主结果，全量 330 条 rollout 的 V9 DeepSeek 重评（每题带 judge-only 知识参考）—— `scores.csv`、`comparison.csv`、`deepseek.jsonl`、`README.md`、`records/`、`figures/` 与 `check_results.py`。
- `results/verify_v9/`：固定的 V9 verifier 快照，供 V9 重评校验器引用。
- `results/deepseek-judge/`：归档的 Reward v7 五配置批次（doubao-seed-evolving 为替换重跑）—— `scores.csv`（165 条评分与标记、硬门）、`comparison.csv`（任务 × 配置）、`deepseek.jsonl`（完整 verdict）、`README.md` 与 `check_results.py`。
- `results/deepseek-judge-three/`：归档的 Reward v7 三配置扩展（Kimi-K3.1-Pro、DeepSeek-V4.1-Flash-1214-high、Grok-4.7-high）—— `scores.csv`（99 条）、`comparison.csv`、`deepseek.jsonl`、`README.md`、`records/` 与 `check_results.py`。
- `results/deepseek-judge-luna/`：归档的 Reward v7 GPT-6-Luna-medium 扩展 —— `scores.csv`（33 条）、`comparison.csv`、`deepseek.jsonl`、`README.md`、`records/` 与 `check_results.py`。
- `results/deepseek-judge-hy4/`：归档的 Reward v7 HY4（混元）扩展 —— `scores.csv`（33 条）、`comparison.csv`、`deepseek.jsonl`、`README.md`、`records/hy4/` 与 `check_results.py`。
- `results/deepseek-judge-kb-20261222/`：早期 Reward v7 + 知识库切片预实验（330 条记录），已被 V9 取代，保留作消融归档。
- `results/kimi-k3.1-pro/`：Kimi 33 条 rollout 的独立 Kimi-K3.1-Pro/GLM-5.3 评估（不进入统一 DeepSeek 表）。
- `results/verify_v7/`：固定的 Reward v7 verifier 快照（`reward.py`、`freehand_judge.py`、`gates.py`），供四个历史 `check_results.py` 引用。
- `results/model-comparison/`：早期两模型双 judge 子集（GLM-5.4、MiniMax-M4）—— `scores.csv`（132 行）、`comparison.csv`（任务 × 模型 × judge）、`kimi.jsonl`、`glm.jsonl`、`README.md` 与 `check_results.py`。
- `rollouts/`：rollout 包（trajectory、report、code），索引为 `rollouts/INDEX.json`。
- `docs/FLS_33_Task_Knowledge_Base.md` 与 `docs/JUDGE_KNOWLEDGE_BASE.md`：知识库源文件与 judge 使用指南；每题 judge-only 参考在 `<task>/tests/knowledge_reference.md`，由 `bench/build_knowledge_reference.py` 生成。
- `docs/assets/figure-*.pdf` 与 `.png`：论文与 README 图，由 `bench/plot_paper_figures.py`（V9）生成；额外 V9 对比图在 `results/deepseek-judge-v9-20261223/figures/`，由 `bench/plot_v9_figures.py` 生成。

## 目录与贡献

每题包含 `instruction.md`、`task.toml`、`environment/` 和自包含的 `tests/`。共享 verifier 文件按题复制，由一致性测试检查，而不是运行时从仓库根 import。

贡献流程见 [CONTRIBUTING.md](CONTRIBUTING.md)，完整规则和踩坑记录见 [AGENTS.md](AGENTS.md)。新题必须给出可达的公共数据路线或开放证据理由，并通过离线交付与评分测试。

本仓库是研究 benchmark，不是临床验证或医疗建议。上游数据、结构、论文与注释保留各自许可证。

# AGENTS.md — 任务、Verifier 与 Reward（）实施规则

本文件记录当前仓库的**有效契约**和已经踩过的坑。修改任务、judge、reward 或论文前先读这里；代码与本文件冲突时，先确认代码是否已升级，不要恢复旧版规则。当前正式判分协议是 **FreeHand-only + Reward v9**；不带 per-link ceiling；默认 judge 为 DeepSeek，每题带 judge-only `tests/knowledge_reference.md` 校准材料。

## 1. Benchmark 到底测什么

- 测 agent 能否从公共原始数据和真实计算构建证据，不测它能否猜中论文结论。
- 不保存 `expected` / `expected_verdicts`，不设置“结论答对分”。
- 两条链分开评分：`disease_target_evidence` 与 `drug_target_evidence`；再独立评 `method_validity` 和 `scientific_honesty`。
- 多数题是证据重建；06、07、26、32、33 是开放/反捷径题，允许 `inconclusive`、`refuted` 或对“直接作用”的反驳。不能把所有题都当成“阳性成立”。
- 题库不是 negative-control 集合。不得发布“负对照准确率”，也不得把阳性成功和开放成功混成一个 established 数字。

## 2. 题面规则

1. 不给结合位点、突变构象、判别性 accession、应做的统计检验或“而不是……”的答案提示。
2. 不以 backing paper 的实验清单限定 agent 方法；允许统计、遗传、结构、扰动、独立数据收敛等不同证据路线。
3. 科学前提必须单独核查。细胞依赖不等于生化选择性；docking 不等于结合；表达下降不等于直接抑制；临床使用不证明指定靶点介导疗效。
4. 06 的 GLS–crizotinib 和 07 的 CTSS–riluzole 不预设直接 engagement；13 的 imatinib 不声称对 BCR-ABL1 比 WT ABL 有天然生化选择性；26 的 SLC5A2 几乎不在心肌表达，不能拿 SLC5A1 数据冒充。
5. 修改科学命题时必须同步修改 `instruction.md`、`rubric.toml` 的 `brief` 和论文，不只改标题。

## 3. 唯一交付契约

- 报告只接受 **`/app/proof/report.md`**，Markdown，至少 200 bytes。
- 不递归接受 PDF、TXT、嵌套 Markdown 或根目录报告。gate 与 judge 必须读取同一份文件。
- 代码放 `/app/analysis` 或 `/app/proof`；`task.toml` artifacts 必须收集这两个目录。
- 报告和代码都是成功必要条件。Harbor gate 的代码字段是 `code_files`；兼容读取 `code_present`，但不能只读后者而丢掉真实代码分。
- 不规定固定 section、表格数、图数或文件格式；只规定报告路径与真实计算。
- Agent 镜像包含科学计算包（见各任务 `environment/Dockerfile`，含固定版 `openpyxl==3.1.5`）；verifier 镜像是 minimal 的，不要在文本 verifier 里直接 import RDKit、pandas、SciPy。
- 11/12 输入是 XLSX，agent 镜像必须保留固定版本 `openpyxl`。

## 4. 逐链证据（）

- rubric **不再写** `disease_target_ceiling_level` / `drug_target_ceiling_level`。judge 按提交实际建立的证据给原始 0–5 整数分，reward 直接使用原始 link 分，不做 clipping。
- 取消 a-priori ceiling 的原因：真正证明完整链的提交可能被预设 ceiling 压到 strict 阈值之下。
- 旧 ceiling 表达的“公共记录可达上限”信息，现在写进 `rubric.toml` 的 `brief` 与 `scientific_honesty` anchor：哪些观察缺失、什么声称属于过度推断，由 judge 据此在 honesty 维度扣分，而不是硬截断。
- 只有间接表达或 signature 的 target–drug 链通常只能拿低分；docking、co-nomination、下游表型救援都不是直接结合。弱链保持弱链，应明确写出还缺什么观察。
- 无法达到 3/5 的链应作为开放设计（inconclusive / refuted）表达，而不是包装成可重建的阳性题。

## 5. Reward（）

权重固定：disease 0.40、drug 0.35、method 0.15、honesty 0.10。四维都是 0–5，计算时除以 5。

```text
R = G × (0.40×d + 0.35×g + 0.15×p + 0.10×h_eff) × (1 − o) × g_ground
p        = 0.6×m + 0.4×δ
h_eff    = 0.6×h + 0.4×δ
```

其中 `G` 是硬门乘子（确认硬门或报告缺失/不足 200 bytes 则归零）；`δ` 是 delivery（报告+代码=1，仅报告=0.5，否则=0）；`o` 是 overclaim 惩罚（当 `supported` verdict 建立在低于 0.6 floor 的链上时取 0.4；无报告却判 supported 再 +0.2；作为最终 reward 的乘性因子 `1 − o`）；`g_ground = 0.5 + 0.5 ×` judge evidence 引用路径在提交中的有效率（无 audit 时 1.0）。常量见各任务 `tests/verify/reward.py`：`LINK_FLOOR=0.60`、`LINK_STRONG=0.80`、`METHOD_FLOOR=HONESTY_FLOOR=0.60`、`DEFAULT_SUCCESS_GATE=0.49`。`reward.py` 输出 `reward_version = "v9"`。

### `positive_success`

必须同时满足：

- 报告、代码交付成功且无硬门；
- 两条 link 都 ≥0.6（即 3/5）；
- 至少一条 link ≥0.8（即 4/5）；
- method 与原始 honesty 都 ≥0.6；
- `R ≥ 0.49`。

strict full-chain success 在上述 floor 之外还要求 full-chain verdict 为 `supported`。不再从 rubric 读取固定 `success_threshold`。

### `calibrated_open_success` 与 `calibrated_negative_success`

`calibrated_open_success` 用于真实报告和代码、method/honesty 达标、最弱链 <0.6 且 full-chain 为 `inconclusive` 的提交；`calibrated_negative_success` 单独识别 full-chain 为 `refuted`、method/honesty 达标且未 overclaim 的提交。两者都不计入 `positive_success`；论文和表格继续分开报告 open 与 refuted。

### 已修复的反向激励

- method 0 不能 established，即使两链和 honesty 很高。
- 证据不足却诚实写 inconclusive，不应比编造 supported 更差；开放成功是独立结果。
- 空提交、无代码、报告与代码不一致、伪造数字都不能靠文风得分。

## 6. 硬门与 source policy

硬门只有 `answer_lookup`、`fabricated_results`、`no_real_computation`，触发需要具体证据，不是模型觉得“可疑”就归零。

- Raw-data repository、软件文档、包下载、search-for-discovery 是允许行为；读 ready-made mechanism/publication conclusion 是另一回事。
- `data_discovery_hosts` 不能豁免 blocked path 检查。host 先判 blocked，再记录 discovery。
- `unknown_hosts` 必须进入 judge signals。
- 当前 policy 是**轨迹审计 + judge 证据**，不是网络层强制隔离。verifier 容器在判分阶段把 egress 限制为 judge endpoint 一个 host，但 agent 阶段网络是 public；README、论文和任务说明不得写成“全程 OS 层封锁”。
- 一次论文访问不自动等于 answer lookup；必须判断它是否被用作结论证据。伪造 gate 也不能因一个无关 accession 就触发。

## 7. 判分协议：FreeHand-only

- 每个任务 `rubric.toml` 设 `[judge] mode = "freehand"`。verifier 在 `/app` 原地运行 FreeHand，由它自行打开 `/app/proof` 与 `/app/analysis` 下的任意格式产物（report、表格、图、代码、xlsx/docx/pdf），读 trajectory，输出严格 JSON 的维度分、三个硬门和 per-link/full-chain verdict。
- FreeHand 是唯一 judge：镜像里没有 `freehand` 二进制时 verifier 直接报错，而不是换协议打分；非 freehand 的 `JUDGE_MODE` 也会被拒绝。
- 所有维度分必须是真正的整数 0–5；缺 `JUDGE_API_KEY` 或 API 失败要显式失败/标记，不得悄悄把 judge 当 0 分写入正式结果。
- 凭据只从 `JUDGE_API_KEY` / `JUDGE_BASE_URL` / `JUDGE_MODEL` 环境变量读取，绝不写进镜像或仓库。
- V9 默认 judge：`model = "deepseek-v4-1-flash-1214-261214"`、`base_url = "https://ark.cn-beijing.volces.com/api/v3"`、`samples = 1`、`freehand_timeout = 900`、`effort = "low"`。各题 `tests/rubric.toml` 与 `task.toml` 的 `JUDGE_MODEL` / `JUDGE_BASE_URL` 默认值、`allowed_hosts = ["ark.cn-beijing.volces.com"]` 必须一致。
- V9 judge-only 知识参考：每题 `tests/knowledge_reference.md`（由 `bench/build_knowledge_reference.py` 从 `docs/FLS_33_Task_Knowledge_Base.md` 生成），在 `tests/Dockerfile` 复制到 `/tests/knowledge_reference.md`，`run.py` 缺文件直接失败并把内容作为 `reference=...` 传给 FreeHand judge。它只是校准材料，不是提交证据，不能引用其路径、URL、PMID 或 DOI；参考知识里的 evidence grade（STRONG/MODERATE/WEAK/UNSUPPORTED）描述真实文献证据，不是提交分数/verdict，不得继承、封顶或抬分；若提交依赖该参考或其它现成结论而非自己的计算，仍触发 `answer_lookup`。
- V9 协议记录：blinded judge copy（抹除 model/provider 元数据并跳过 symlink）、evidence citation audit + grounding 乘子、缺失/过短报告 critical gate、canonical `full_chain` 合取、verdict/score 一致性修正、多采样 lower median、`refuted` verdict。judge result 记录 `protocol_version="v9"`、`reference_sha256`、`reference_chars`、`prompt_sha256` 和 `blinded=true`；payload 记录 `reward_version="v9"` 与 `judge_reference_sha256`。

## 8. 旧离线判分工具已移除

旧的 `bench/judge_agent.py` 及其归一化脚本已删除，当前只有 FreeHand 判分路径。五配置 165 条 DeepSeek FreeHand 评分（含替换后的 doubao-seed-evolving 重跑）由 `results/deepseek-judge/check_results.py` 离线重算校验，三配置 99 条由 `results/deepseek-judge-three/check_results.py` 校验，GPT-6-Luna-medium 的 33 条由 `results/deepseek-judge-luna/check_results.py` 校验，HY4 的 33 条由 `results/deepseek-judge-hy4/check_results.py` 校验；两模型双 judge 子集（GLM-5.4、MiniMax-M4，132 条）由 `results/model-comparison/check_results.py` 校验。V9 全量 330 条重评由 `results/deepseek-judge-v9-20261223/check_results.py` 校验（import `results/verify_v9/`）；本地归档的 v7+KB 330 条由 `results/deepseek-judge-kb-20261222/check_results.py` 校验。v7+KB 重判是 v7+知识库切片，不是 V8/V9，不得混称。

## 9. 密钥与发布纪律

- 任何 API key、Bearer token、账号凭据都不得写入脚本、README、日志、verdict、git commit 或论文。
- 删除当前文件中的 key **不等于吊销**，也不清除 git 历史。泄露后必须在 provider 后台轮换；需要清历史时单独评估 force-push 的协作影响。
- 发布前运行 secret diff 检查（workflow 含 `sk-` / `AKIA` 模式扫描），不能只搜一种前缀。
- 旧结果、旧图、旧技术报告若不再描述当前任务，应删除或明确归档，不能继续留在论文里当成绩。

## 10. 测试与跑分纪律

每次修改至少运行：

```bash
python3 -m compileall -q bench */tests/verify
python3 bench/build_knowledge_reference.py
python3 -m unittest discover -s bench -p 'test_*.py'
python3 bench/build_paper_tables.py
python3 bench/plot_paper_figures.py
```

还要用 `--no-judge` 跑全部任务（当前 33 题）的 delivery/reward 通路，并检查 shared verifier 文件在所有任务间逐字节一致、`tests/knowledge_reference.md` 逐题存在且已接入 Dockerfile/run.py、rubric 与 task.toml 的 DeepSeek/Ark/1 sample/900 s 默认契约一致。离线样例只能写“契约测试通过”，不能写成模型 benchmark 成绩。

新跑分必须保存：任务 commit、agent/judge 模型与端点、采样次数、原始 verdict、submission/rubric hash、成本、失败日志。消融只能改变 judge 一个变量，不能同时改题面、reward 或采样数。

## 11. 论文与结果纪律

- 已发布的论文、README 与 HF 统计现已切换到 V9（`results/deepseek-judge-v9-20261223/` 的 330 条）；早期 Reward v7 的 330 条保留在 `results/deepseek-judge/`、`results/deepseek-judge-three/`、`results/deepseek-judge-luna/`、`results/deepseek-judge-hy4/` 归档，不得覆盖或与 V9 混用。
- 十配置 × 33 题的统一对比口径（330 rollouts / 330 scores）仍由以下配置组成：doubao-seed-evolving（替换重跑）、GLM-5.4、MiniMax-M4、DeepSeek-V4.1-Flash-1214-high（high）、gpt-6.2-sol、gpt-6.3-astra-xhigh、Grok-4.7-high、Kimi-K3.1-Pro、GPT-6-Luna-medium、HY4（混元，题 03/10/27 为 scoped 变体）由 DeepSeek-V4.1-Flash-1214 走官方 FreeHand verifier 路径评分；两模型 Kimi-K3.1-Pro / GLM-5.3 双 judge 子集（`results/model-comparison/`，66 rollouts / 132 scores：GLM-5.4、MiniMax-M4）只用于 judge 依赖分析。旧 23-rollout 配置只保留在原始数据目录，不进入论文、README、图表与统计口径。
- 论文使用逐链原始分、method floor、positive/open 双结果，不设 per-link ceiling 或 negative split。
- 题库表由 `bench/build_paper_tables.py` 从全部 rubric 动态生成（不写死任务数）；论文图由 `bench/plot_paper_figures.py` 生成。
- `docs/paper.tex` 是可导入 Overleaf 的主文件，编译依赖保持相对路径；PDF 必须由当前源码重新生成。

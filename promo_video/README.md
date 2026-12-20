# Frontier Life Science 1.0 — 宣传影片

一支 84 秒、1920×1080、30 fps 的「Apple 发布会」质感宣传片，配乐与音效全部原创合成。提供中文版与英文版，画面、节奏、音轨完全一致。

**已发布 / Published**

- Hugging Face 数据集卡片（内嵌两版成片）：<https://huggingface.co/datasets/scalingX/frontier-life-science-1.0#promo-film>
- GitHub 仓库 README（中英文版均已嵌入海报与视频链接）：[English](../README.md#promo-film) · [中文](../README.zh-CN.md#宣传片)
- Hugging Face 直链：[English MP4](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/promo_video/out/frontier_life_science_1.0_promo_en.mp4) · [中文 MP4](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/promo_video/out/frontier_life_science_1.0_promo_zh.mp4)

## 成片

| 文件 | 说明 |
|---|---|
| [out/frontier_life_science_1.0_promo_zh.mp4](out/frontier_life_science_1.0_promo_zh.mp4) | 中文主版本，84.0 s，1080p / 30 fps，H.264 High + AAC 320k |
| [out/frontier_life_science_1.0_promo_en.mp4](out/frontier_life_science_1.0_promo_en.mp4) | 英文版本，规格同上 |
| [out/poster_zh.png](out/poster_zh.png) · [out/poster_en.png](out/poster_en.png) | 16:9 封面 / 海报（1920×1080） |
| [out/storyboard_zh.jpg](out/storyboard_zh.jpg) · [out/storyboard_en.jpg](out/storyboard_en.jpg) | 15 帧成片分镜总览 |
| [audio/score_master.wav](audio/score_master.wav) | 独立母带音轨，48 kHz / 24-bit 立体声，约 -13.6 LUFS，真峰值 -1.3 dBFS |
| [audio/score_overview.png](audio/score_overview.png) | 母带波形与频谱总览 |

成片编码参数：1920×1080，30 fps，2520 帧，84.00 s；视频约 6.9 Mbps，音频 48 kHz 立体声 AAC 约 312 kbps；共约 73 MiB。音画对齐校验：音轨相对母带偏移 0.0 ms，相关系数 0.9999。

## 叙事结构

| 时间 | 段落 | 画面与信息 |
|---|---|---|
| 0.0–6.0 | Cold Open | “结论，可以猜。/ 证据，必须亲手构建。” 黑场中的证据网络缓缓浮现 |
| 6.0–12.0 | 三个东西 | 只给 Disease → Target → Drug；以 Task 01 为例：IPF / TNIK / Rentosertib |
| 12.0–16.8 | 两条链 | Disease → Target（机制，而非相关）；Target → Drug（结合，而非下游表型） |
| 16.8–21.6 | 33 | 大白场：33 个真实命题，33 枚玻璃卡片依次点亮；“没有标准答案，猜对不得分” |
| 21.6–28.8 | 片名揭晓 | FRONTIER LIFE SCIENCE / BENCH 1.0 / “让证据，成为答案。” |
| 28.8–36.0 | Task 01 | 只给 triplet；公开原始数据标签：GEO、GTEx、PDB、DepMap、PubChem |
| 36.0–43.2 | 交付契约 | “没有代码，就不算证明。” 终端执行 → 生成 Markdown 报告；只有报告没有代码不可能成功 |
| 43.2–50.4 | 判分协议 | 四个维度权重 40 / 35 / 15 / 10；FreeHand judge 阅读完整轨迹；三道硬门触发即 G=0 |
| 50.4–58.8 | 实测结果 | 330 次 rollout、10 个 agent 的 strict 完整链排行；36 / 330 闭环（10.9%） |
| 58.8–66.0 | 差距 | Fluent, and still unproven：方法 3.92、诚实 4.90，但两条证据链仅 3.35 / 3.44 |
| 66.0–70.8 | 标准 | Every claim, traceable. / Every step, reproducible. / Every answer, earned. |
| 70.8–84.0 | 终章与落版 | 片名回归，随后 GitHub、Hugging Face 数据集与 README 信息落版 |

## 数据与事实来源

片中所有数字与措辞均来自仓库本身（`README.md` / `README.zh-CN.md` / `AGENTS.md` / `01-ipf-tnik-rentosertib/instruction.md`）：

- 33 道 Harbor 任务、10 套 Codex-CLI agent 配置、330 次 rollout。
- 排行：gpt-6.2-sol 9/33（均值 0.788）、doubao-seed-evolving 8（0.727）、MiniMax-M4 5（0.819）、gpt-6.3-astra-xhigh 3（0.778）、DeepSeek-V4.1-Flash-1214 3（0.726）、DeepSeek-V4.1-Flash-1214-high 3（0.645）、GPT-6-Luna-medium 2（0.648）、Grok-4.7-high 1（0.761）、Kimi-K3.1-Pro 1（0.675）、GLM-5.4 1（0.547）。
- 36 / 330 次评分达到 strict 完整证据链闭环（10.9%）。
- 四维均值：方法有效性 3.92、科学诚实 4.90、疾病→靶点 3.35、靶点→药物 3.44（满分 5）。
- 权重：疾病→靶点 0.40、靶点→药物 0.35、方法有效性 0.15、科学诚实 0.10；硬门：`answer_lookup`、`fabricated_results`、`no_real_computation`。
- Task 01 示例：Idiopathic pulmonary fibrosis / TNIK / Rentosertib。

片中终端与 `report.md` 为流程示意，不包含任何具体任务的实验结论或虚构数值；审稿/评分说明均取自 README 与 AGENTS.md 的正式契约。

## 视觉与声音

- **视觉**：SF Pro Display + PingFang SC；深空黑 `#04060a`、暖白 `#f5f5f7`，薄荷绿—青—紫—琥珀渐变；玻璃拟态、柔光晕、细颗粒与暗角；五次明暗切换全部由脚本逐帧计算。每帧画面是时间 t 的确定性函数（`window.renderAt(t)`），不存在 CSS 计时器或随机帧。
- **背景主视觉**：三张 16:9 主视觉由图像模型生成（`assets/fls-bg-dark-helix.jpg`、`fls-bg-light-glass.jpg`、`fls-bg-constellation.jpg`），仅作物料底图，再叠加程序化渐变、粒子与排版。
- **声音**：D 大调、100 BPM 原创配乐（`make_score.py`，纯 NumPy/SciPy 合成，无采样、无第三方音乐）。层次包括毛毡/玻璃钢琴、滤波锯齿铺底、拨弦八分/十六分琶音、次低频、轻量四拍底鼓与拍手、铃音、上行 riser、whoosh、冲激低频与卷积混响；全部对白/画面节点均按时间轴逐点排程（节点三连音、33 卡片波、环形成环、代码行、十行条形图、36 环、终章三句等）。

## 复现

依赖：macOS、Python 3（numpy / scipy）、ffmpeg、Node.js、Playwright 与系统 Chrome。

```bash
cd frontier-life-science-1.0/promo_video

# 1. 合成并母带处理配乐
python3 make_score.py
ffmpeg -y -i score_raw.wav -af "loudnorm=I=-14:TP=-1.3:LRA=9" -ar 48000 -c:a pcm_s24le audio/score_master.wav
rm score_raw.wav

# 2. 渲染成片（先 `npm i playwright`，或把 PLAYWRIGHT_PATH 指向 playwright 包目录）
node render.cjs --lang zh --out out/frontier_life_science_1.0_promo_zh.mp4
node render.cjs --lang en --out out/frontier_life_science_1.0_promo_en.mp4

# 片段预览
node render.cjs --lang zh --out out/preview.mp4 --start 21.2 --end 24.2
```

单语言全片渲染约 2 分钟（JPEG 96 采集 → x264 CRF 15 slow）。`render.cjs` 会先尝试 `require('playwright')`，否则读取 `PLAYWRIGHT_PATH` 环境变量。

## 文件结构

| 文件 | 作用 |
|---|---|
| `index.html` / `styles.css` | 12 个场景的 DOM、中英文案（`data-en` / `data-zh`）、版式与玻璃/渐变系统 |
| `scene.js` | 84 秒确定性时间轴：入场、场景转场、计数器、图表、环形进度、片尾等 |
| `render.cjs` | Playwright + CDP 截帧 → ffmpeg raw 管道 → H.264/AAC |
| `make_score.py` | 原创配乐与音效合成、总线平衡、混响与母带前处理 |
| `audio/score_master.wav` | 已做响度母带的成片音轨 |
| `assets/` | 三张生成式主视觉与生成请求记录 |
| `out/` | 中英文成片、海报、分镜总览 |

## 二次修改

- 文案：改 `index.html` 中成对出现的 `data-en` / `data-zh`。
- 节奏：段落边界在 `scene.js` 末尾的 `SCENES` 表；各场景入场时刻在各 `animS*` 函数里；改完后同步调整 `make_score.py` 的排程时间并重新生成音轨。
- 配色：改 `styles.css` 顶部 `:root` 变量；背景主视觉替换 `assets/` 中同名文件即可。

#!/usr/bin/env python3
"""Figures for the V9 DeepSeek rejudge (330 rollouts, judge-only knowledge reference)."""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[1]
V9 = ROOT / "results" / "deepseek-judge-v9-20261223"
KB = ROOT / "results" / "deepseek-judge-kb-20261222"
OUT = V9 / "figures"
OUT.mkdir(parents=True, exist_ok=True)

AGENTS = ["doubao", "glm-5.4", "minimax-m4", "deepseek-v4.1-flash-1214-high",
          "gpt-6.2-sol", "gpt-6.3-astra-xhigh", "grok-4.7-high", "kimi-k3.1-pro",
          "gpt-6-luna-medium", "hy4"]
ALABEL = {
    "minimax-m4": "MiniMax-M4",
    "doubao": "doubao-seed-evolving",
    "gpt-6.2-sol": "gpt-6.2-sol",
    "gpt-6.3-astra-xhigh": "gpt-6.3-astra-xhigh",
    "deepseek-v4.1-flash-1214-high": "DeepSeek-V4.1-Flash-1214-high",
    "grok-4.7-high": "Grok-4.7-high",
    "kimi-k3.1-pro": "Kimi-K3.1-Pro",
    "glm-5.4": "GLM-5.4",
    "gpt-6-luna-medium": "GPT-6-Luna-medium",
    "hy4": "HY4",
}
SHORT = {
    "minimax-m4": "MiniMax-M4",
    "doubao": "doubao",
    "gpt-6.2-sol": "gpt-6.2-sol",
    "gpt-6.3-astra-xhigh": "astra-xhigh",
    "deepseek-v4.1-flash-1214-high": "DeepSeek-high",
    "grok-4.7-high": "Grok-4.7-high",
    "kimi-k3.1-pro": "Kimi-K3.1-Pro",
    "glm-5.4": "GLM-5.4",
    "gpt-6-luna-medium": "Luna-medium",
    "hy4": "HY4",
}
ACOLOR = {
    "minimax-m4": "#4e9a7a", "doubao": "#2f7ea8", "gpt-6.2-sol": "#7d6aa8",
    "gpt-6.3-astra-xhigh": "#a85b7f", "deepseek-v4.1-flash-1214-high": "#9b5a2b",
    "grok-4.7-high": "#5f8d4e", "kimi-k3.1-pro": "#4c6fa8", "glm-5.4": "#8a8f98",
    "gpt-6-luna-medium": "#c2a83e", "hy4": "#b23a48",
}
OUT_COLOR = {"strict": "#2c7a5a", "partial": "#a9c6dc", "open": "#d9b25c",
             "neg": "#7d5ba6", "neither": "#d6d8dc"}
OUT_LABEL = {"strict": "strict", "partial": "partial", "open": "calibrated open",
             "neg": "refuted-calibrated", "neither": "neither"}
INK = "#000000"
GRID = "#d9d9d9"

plt.rcParams.update({
    "font.family": "Arial", "font.size": 8.0,
    "axes.edgecolor": INK, "axes.linewidth": 0.6,
    "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "text.color": INK,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.4, "ytick.major.size": 2.4,
})


def clean(ax, axis="x"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK)
        ax.spines[s].set_linewidth(0.6)
    if axis:
        ax.grid(axis=axis, color=GRID, linewidth=0.5)
        ax.set_axisbelow(True)


def panel(ax, text):
    ax.text(-0.015, 1.045, text, transform=ax.transAxes, ha="left", va="bottom",
            fontsize=9.0, color=INK)


def save(fig, out):
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight", pad_inches=0.03)
    fig.savefig(out.with_suffix(".png"), dpi=300, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    print("wrote", out.with_suffix(".png"))


df = pd.read_csv(V9 / "scores.csv")
df["strict"] = df["strict"].astype(int)
df["positive_success"] = df["positive_success"].astype(int)
df["calibrated_open_success"] = df["calibrated_open_success"].astype(int)
df["calibrated_negative_success"] = df["calibrated_negative_success"].astype(int)


def outcome(r):
    if r.strict == 1:
        return "strict"
    if r.calibrated_negative_success == 1:
        return "neg"
    if r.positive_success == 1:
        return "partial"
    if r.calibrated_open_success == 1:
        return "open"
    return "neither"


df["outcome"] = df.apply(outcome, axis=1)
pivot = df.pivot_table(index="task", columns="agent", values="reward", aggfunc="first")
TASKS = sorted(df.task.unique())
ORDER = sorted(AGENTS, key=lambda a: (-int(df[df.agent == a].strict.sum()), -pivot[a].mean()))

kb = None
if (KB / "deepseek.jsonl").is_file():
    import json
    kb_rows = [json.loads(line) for line in (KB / "deepseek.jsonl").read_text(encoding="utf-8").splitlines() if line.strip()]
    if len(kb_rows) == 330:
        kb = pd.DataFrame(kb_rows)


def fig_leaderboard(out):
    fig, ax = plt.subplots(figsize=(7.06, 4.65))
    y = np.arange(len(ORDER))
    strict = [int(df[df.agent == a].strict.sum()) for a in ORDER]
    vals = [pivot[a].mean() for a in ORDER]
    ax.barh(y, strict, height=0.64, color=[ACOLOR[a] for a in ORDER],
            edgecolor="white", linewidth=0.5, zorder=2)
    for i, (a, v, s) in enumerate(zip(ORDER, vals, strict)):
        ax.text(s + 0.22, i, f"{s}/33", va="center", ha="left", fontsize=8.2, color=INK)
        ax.text(18.6, i, f"mean {v:.3f}", va="center", ha="left", fontsize=8.0, color=INK)
    ax.set_yticks(y, [f"#{i + 1}  {ALABEL[a]}" for i, a in enumerate(ORDER)], fontsize=8.2)
    ax.set_ylim(len(ORDER) - 0.45, -0.55)
    ax.set_xlim(0, 22.6)
    ax.set_xticks([0, 4, 8, 12, 16])
    ax.set_xlabel("strict full-chain closures (/33), V9 DeepSeek judge", fontsize=8.4)
    ax.tick_params(axis="y", length=0)
    clean(ax, "x")
    fig.subplots_adjust(left=0.355, right=0.99, top=0.97, bottom=0.21)
    save(fig, out)


def fig_outcomes(out):
    fig, ax = plt.subplots(figsize=(7.06, 4.65))
    keys = ("strict", "partial", "open", "neg", "neither")
    for i, a in enumerate(ORDER):
        g = df[df.agent == a]
        left = 0
        for k in keys:
            n = int((g.outcome == k).sum())
            if not n:
                continue
            ax.barh(i, n, left=left, color=OUT_COLOR[k], height=0.64,
                    edgecolor="white", linewidth=0.5)
            if n >= 3:
                ax.text(left + n / 2, i, str(n), ha="center", va="center", fontsize=8.0,
                        color="white" if k == "strict" else INK)
            left += n
    ax.set_yticks(range(len(ORDER)), [ALABEL[a] for a in ORDER], fontsize=8.0)
    ax.invert_yaxis()
    ax.set_xlim(0, 33.6)
    ax.set_xticks([0, 5, 10, 15, 20, 25, 30])
    ax.set_xlabel("rollouts (V9)", fontsize=8.4)
    ax.tick_params(axis="x", labelsize=8.0)
    clean(ax, "x")
    handles = [Patch(facecolor=OUT_COLOR[k], label=OUT_LABEL[k]) for k in keys]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=5,
              frameon=False, fontsize=7.8, handlelength=0.9, columnspacing=1.1)
    fig.subplots_adjust(left=0.275, right=0.99, top=0.97, bottom=0.20)
    save(fig, out)


def fig_heatmap(out):
    cols = ORDER
    mat = np.full((len(TASKS), len(cols)), np.nan)
    for ti, t in enumerate(TASKS):
        for ci, a in enumerate(cols):
            mat[ti, ci] = pivot.loc[t, a] if a in pivot.columns else np.nan
    cmap = LinearSegmentedColormap.from_list("g", ["#f5f2ea", "#c7dbd0", "#5f9a86", "#2c6b54"])
    cmap.set_bad("#ece9e1")
    fig, ax = plt.subplots(figsize=(7.06, 7.05))
    im = ax.imshow(np.ma.masked_invalid(mat), aspect="auto", cmap=cmap, vmin=0, vmax=1)
    ax.set_xticks(range(len(cols)), [SHORT[a] for a in cols], fontsize=6.7, rotation=38, ha="right")
    ax.set_yticks(range(len(TASKS)), TASKS, fontsize=7.3)
    for ti in range(len(TASKS)):
        for ci in range(len(cols)):
            v = mat[ti, ci]
            if np.isfinite(v):
                ax.text(ci, ti, f"{v:.2f}", ha="center", va="center", fontsize=6.6,
                        color="white" if v >= 0.78 else "#1b1b1b")
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.025)
    cb.set_label("V9 reward", rotation=90, fontsize=8.0)
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=7.4)
    fig.tight_layout()
    save(fig, out)


def fig_insights(out):
    fig, axes = plt.subplots(2, 2, figsize=(7.06, 5.15))
    judged = df[df.judge_skipped == 0]

    ax = axes[0, 0]
    dims = [("dim_disease_target_evidence", "disease→\ntarget"),
            ("dim_drug_target_evidence", "target→\ndrug"),
            ("dim_method_validity", "method"),
            ("dim_scientific_honesty", "honesty")]
    vals = [judged[d].mean() for d, _ in dims]
    ax.bar(range(4), vals, color=["#6c8fab", "#8fb0c4", "#a9c6dc", "#2c7a5a"], width=0.62)
    for i, v in enumerate(vals):
        ax.text(i, v + 0.07, f"{v:.2f}", ha="center", va="bottom", fontsize=7.8)
    ax.set_xticks(range(4), [lbl for _, lbl in dims], fontsize=7.7)
    ax.set_ylim(0, 5.95)
    ax.set_yticks([0, 1, 2, 3, 4, 5])
    ax.set_ylabel("mean rubric score", fontsize=8.0)
    ax.tick_params(axis="y", labelsize=7.8)
    n5 = int((judged.dim_scientific_honesty == 5).sum())
    ax.text(3, 5.48, f"{n5}/{len(judged)} = 5", ha="center", va="bottom", fontsize=7.4, color=INK)
    clean(ax, "y")
    panel(ax, "a")

    ax = axes[0, 1]
    placements = {
        "gpt-6.2-sol": (0.813, 16.0, "left", "center"),
        "minimax-m4": (0.797, 15.0, "right", "center"),
        "hy4": (0.751, 14.0, "center", "bottom"),
        "deepseek-v4.1-flash-1214-high": (0.725, 11.0, "left", "center"),
        "gpt-6.3-astra-xhigh": (0.707, 11.0, "right", "center"),
        "grok-4.7-high": (0.715, 9.0, "left", "center"),
        "kimi-k3.1-pro": (0.700, 8.0, "right", "center"),
        "doubao": (0.749, 7.0, "center", "bottom"),
        "glm-5.4": (0.512, 5.0, "left", "center"),
        "gpt-6-luna-medium": (0.654, 4.0, "left", "center"),
    }
    for a in AGENTS:
        m = pivot[a].mean()
        s = int(df[df.agent == a].strict.sum())
        ax.scatter(m, s, s=34, color=ACOLOR[a], zorder=3, edgecolor="white", linewidth=0.5)
        tx, ty, ha, va = placements[a]
        ax.text(tx, ty, SHORT[a], ha=ha, va=va, fontsize=7.0, color=INK)
    ax.set_xlim(0.48, 0.86)
    ax.set_ylim(2.5, 17.2)
    ax.set_xticks([0.5, 0.6, 0.7, 0.8])
    ax.set_xlabel("mean Reward", fontsize=8.0)
    ax.set_ylabel("strict closures (/33)", fontsize=8.0)
    ax.tick_params(labelsize=7.8)
    clean(ax, "both")
    panel(ax, "b")

    ax = axes[1, 0]
    gains = []
    for a in AGENTS:
        s = df[df.agent == a]
        ng = s[(s.gate_answer_lookup == 0) & (s.gate_fabricated_results == 0) &
               (s.gate_no_real_computation == 0) & (s.critical_failed == 0)]
        gains.append((SHORT[a], ng.reward.mean() - s.reward.mean(), ACOLOR[a]))
    gains = sorted(gains, key=lambda x: -x[1])
    y = np.arange(len(gains))
    ax.barh(y, [g[1] for g in gains], height=0.58, color=[g[2] for g in gains])
    for i, g in enumerate(gains):
        ax.text(g[1] + 0.0015, i, f"+{g[1]:.3f}", va="center", fontsize=7.2)
    ax.set_yticks(y, [g[0] for g in gains], fontsize=7.4)
    ax.invert_yaxis()
    xmax = max(g[1] for g in gains) * 1.25 + 0.005
    ax.set_xlim(0, xmax)
    ax.set_xlabel("gain after excluding hard-gated / critical runs", fontsize=7.7)
    ax.tick_params(axis="x", labelsize=7.6)
    clean(ax, "x")
    panel(ax, "c")

    ax = axes[1, 1]
    grp = np.where(df.task.str[:2].astype(int) <= 24, "01–24", "25–33")
    x = np.arange(len(AGENTS))
    w = 0.34
    for k, (g, color) in enumerate((("01–24", "#7f8fa0"), ("25–33", "#c98f5a"))):
        vals = [df[(df.agent == a) & (grp == g)].reward.mean() * 100 for a in AGENTS]
        ax.bar(x + (k - 0.5) * w, vals, w, color=color, label="tasks " + g,
               edgecolor="white", linewidth=0.4)
    ax.set_xticks(x)
    ax.set_xticklabels(["doubao", "GLM", "MiniMax", "DS-high", "gpt-6.2", "astra",
                        "Grok", "Kimi", "Luna", "HY4"], fontsize=6.8, rotation=28, ha="right")
    ax.set_ylim(0, 118)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.tick_params(axis="y", labelsize=7.8)
    ax.set_ylabel("mean Reward (%)", fontsize=8.0)
    ax.legend(fontsize=7.3, frameon=False, loc="upper right", handlelength=0.8)
    clean(ax, "y")
    panel(ax, "d")

    fig.subplots_adjust(left=0.115, right=0.99, top=0.955, bottom=0.16, wspace=0.42, hspace=0.58)
    save(fig, out)


def fig_vs_kb(out):
    if kb is None:
        return
    fig, axes = plt.subplots(1, 2, figsize=(7.06, 4.3), gridspec_kw={"width_ratios": [1.15, 1]})

    ax = axes[0]
    means_v9 = {a: df[df.agent == a].reward.mean() for a in AGENTS}
    means_kb = {a: kb[kb.agent == a].reward.mean() for a in AGENTS}
    order = sorted(AGENTS, key=lambda a: -means_v9[a])
    y = np.arange(len(order))
    for i, a in enumerate(order):
        v9m, kbm = means_v9[a], means_kb[a]
        ax.plot([kbm, v9m], [i, i], color="#b8b8b8", lw=1.2, zorder=1)
        ax.scatter(kbm, i, s=26, color="#9aa7b4", zorder=2, edgecolor="white", linewidth=0.4)
        ax.scatter(v9m, i, s=30, color=ACOLOR[a], zorder=3, edgecolor="white", linewidth=0.5)
        ax.text(max(v9m, kbm) + 0.012, i, f"{v9m - kbm:+.3f}", va="center", ha="left", fontsize=7.2)
    ax.set_yticks(y, [ALABEL[a] for a in order], fontsize=7.6)
    ax.invert_yaxis()
    ax.set_xlim(0.45, 0.90)
    ax.set_xlabel("mean Reward", fontsize=8.0)
    ax.tick_params(axis="x", labelsize=7.6)
    clean(ax, "x")
    ax.legend(handles=[Patch(facecolor="#9aa7b4", label="v7+KB"), Patch(facecolor="#777777", label="V9 (agent colour)")],
              loc="lower right", frameon=False, fontsize=7.0, handlelength=0.8)
    panel(ax, "a")

    ax = axes[1]
    rows = []
    for t in TASKS:
        mv = df[df.task == t].reward.mean()
        mk = kb[kb.task == t].reward.mean()
        rows.append((mv - mk, t))
    rows = sorted(rows)
    yy = np.arange(len(rows))
    colors = ["#b23a48" if d < 0 else "#2c7a5a" for d, _ in rows]
    ax.barh(yy, [d * 100 for d, _ in rows], color=colors, height=0.62)
    for i, (d, t) in enumerate(rows):
        if abs(d) >= 0.08:
            ax.text(d * 100 + (-0.6 if d < 0 else 0.6), i, t[:2], va="center",
                    ha="right" if d < 0 else "left", fontsize=6.4)
    ax.axvline(0, color=INK, linewidth=0.6)
    ax.set_yticks([])
    ax.set_xlim(-15, 5)
    ax.set_xlabel("task mean Δ reward (V9 − v7+KB), %", fontsize=7.9)
    ax.tick_params(axis="x", labelsize=7.6)
    clean(ax, "x")
    panel(ax, "b")

    fig.subplots_adjust(left=0.225, right=0.99, top=0.94, bottom=0.19, wspace=0.32)
    save(fig, out)


if __name__ == "__main__":
    fig_leaderboard(OUT / "figure-v9-leaderboard")
    fig_outcomes(OUT / "figure-v9-outcome-mix")
    fig_heatmap(OUT / "figure-v9-heatmap")
    fig_insights(OUT / "figure-v9-insights")
    fig_vs_kb(OUT / "figure-v9-vs-v7kb")

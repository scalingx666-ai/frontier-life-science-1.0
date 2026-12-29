#!/usr/bin/env python3
"""Paper and README figures for the V9 DeepSeek FreeHand evaluation.

Main data: results/deepseek-judge-v9-20261223/scores.csv (10 configurations x 33
tasks = 330 rollouts, Reward v9, judge-only per-task knowledge reference). The
two-model Kimi-K3.1-Pro / GLM-5.3 subset in results/model-comparison/ is retained
only for the judge-dependence figure and comes from the earlier Reward v7 protocol.
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch

from analyze_evidence_gap import compute as compute_gap

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "results" / "deepseek-judge-v9-20261223" / "scores.csv"
DATA_OLD = ROOT / "results" / "model-comparison" / "scores.csv"
ASSETS = ROOT / "docs" / "assets"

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
OLD_AGENTS = ["glm-5.4", "minimax-m4"]
INK = "#000000"
GRID = "#d9d9d9"

plt.rcParams.update({
    "font.family": "Arial", "font.size": 8.0,
    "mathtext.fontset": "custom", "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold",
    "pdf.fonttype": 42, "ps.fonttype": 42,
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
    print("wrote", out.with_suffix(".pdf"))


df = pd.read_csv(DATA)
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
df_old = pd.read_csv(DATA_OLD)
df_old = df_old[df_old.agent.isin(OLD_AGENTS)].copy()
pivot = df.pivot_table(index="task", columns="agent", values="reward", aggfunc="first")
TASKS = sorted(df.task.unique())
ORDER = sorted(AGENTS, key=lambda a: (-int(df[df.agent == a].strict.sum()), -pivot[a].mean()))


def fig_pipeline(out):
    fig, ax = plt.subplots(figsize=(7.06, 2.85))
    ax.set_xlim(0, 100); ax.set_ylim(0, 40); ax.axis("off")
    fills = ["#f6f7f9", "#eef3f8", "#f1f5f1", "#faf5ec"]

    def box(x, w, title, lines, fill):
        ax.add_patch(FancyBboxPatch((x, 10.5), w, 26.5,
                                    boxstyle="round,pad=0,rounding_size=0.8",
                                    linewidth=0.6, edgecolor=INK, facecolor=fill, zorder=2))
        ax.text(x + 1.4, 34.4, title, ha="left", va="top", fontsize=9.2, color=INK)
        for i, line in enumerate(lines):
            ax.text(x + 1.4, 30.3 - i * 4.05, line, ha="left", va="top",
                    fontsize=7.8, color=INK)

    box(1.0, 19.0, "1  Task", ["disease · target · drug", "public raw data only",
                               "fixed deliverables", "2–4 h per rollout"], fills[0])
    box(22.5, 23.0, "2  Agent rollout", ["Codex, isolated container", "/app/proof/report.md",
                                         "/app/analysis + trajectory", "no answer key or web search"], fills[1])
    box(48.0, 25.0, "3  Verifier", ["deterministic delivery gates", "FreeHand judge opens /app",
                                    "judge-only KB calibration", "4 scores · 3 hard gates",
                                    "link and chain verdicts", "sealed egress: judge only"], fills[2])
    box(75.5, 23.5, "4  Reward", ["raw 0–5 evidence per link", "strict · partial · open · refuted",
                                  "hard gate → G = 0"], fills[3])
    for x0, x1 in ((20.0, 22.5), (45.5, 48.0), (73.0, 75.5)):
        ax.add_patch(FancyArrowPatch((x0, 23.7), (x1, 23.7), arrowstyle="-|>",
                                     mutation_scale=9, linewidth=0.7, color=INK,
                                     shrinkA=0, shrinkB=0, zorder=1))
    ax.text(50.0, 4.0,
            r"$R = G\,[\,0.40\,d + 0.35\,g + 0.15\,p + 0.10\,h_{\mathrm{eff}}\,]\,(1-o)\,g_{\mathrm{ground}}$, "
            r"$p = 0.6m + 0.4\delta$, $h_{\mathrm{eff}} = 0.6h + 0.4\delta$",
            ha="center", va="center", fontsize=8.0, color=INK)
    fig.subplots_adjust(left=0.005, right=0.995, top=0.99, bottom=0.01)
    save(fig, out)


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
    ax.set_xlabel("strict full-chain closures (/33)", fontsize=8.4)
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
    ax.set_xlabel("rollouts", fontsize=8.4)
    ax.tick_params(axis="x", labelsize=8.0)
    clean(ax, "x")
    handles = [Patch(facecolor=OUT_COLOR[k], label=OUT_LABEL[k]) for k in keys]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=5,
              frameon=False, fontsize=7.8, handlelength=0.9, columnspacing=1.1)
    fig.subplots_adjust(left=0.275, right=0.99, top=0.97, bottom=0.20)
    save(fig, out)


def fig_agreement(out):
    fig, axes = plt.subplots(1, 2, figsize=(7.06, 2.45))
    for ax, a, letter in zip(axes, OLD_AGENTS, ("a", "b")):
        g = df_old[df_old.agent == a]
        rw = g.pivot_table(index="task", columns="judge", values="reward", aggfunc="first").dropna()
        vv = g.pivot_table(index="task", columns="judge", values="full_chain_verdict", aggfunc="first").dropna()
        r = rw.kimi.corr(rw.glm)
        agree = (vv.kimi == vv.glm).mean()
        xk = rw.kimi * 100; yg = rw.glm * 100
        ax.plot([0, 100], [0, 100], ls="--", lw=0.7, color="#9c9c9c", zorder=1)
        ax.scatter(xk, yg, s=14, color=ACOLOR[a], alpha=0.9, zorder=2, linewidth=0)
        t = (rw.glm - rw.kimi).abs().idxmax()
        ax.annotate(t.split("-")[0], (xk.loc[t], yg.loc[t]), xytext=(4, -8),
                    textcoords="offset points", fontsize=7.4, color=INK)
        ax.set_xlim(-3, 105); ax.set_ylim(-3, 105)
        ax.set_xticks([0, 50, 100]); ax.set_yticks([0, 50, 100])
        ax.set_xlabel("Kimi reward (%)", fontsize=8.0); ax.set_ylabel("GLM reward (%)", fontsize=8.0)
        ax.tick_params(labelsize=7.8)
        ax.set_aspect("equal", adjustable="box")
        clean(ax, "both")
        panel(ax, letter)
        ax.text(0.5, 1.045, ALABEL[a], transform=ax.transAxes, ha="center", va="bottom",
                fontsize=8.6, color=INK)
        ax.text(0.96, 0.04, f"r={r:.2f}  agree {agree:.0%}", transform=ax.transAxes,
                va="bottom", ha="right", fontsize=7.8, color=INK)
    fig.subplots_adjust(left=0.085, right=0.99, top=0.84, bottom=0.22, wspace=0.34)
    save(fig, out)


def fig_evidence_gap(out):
    gap = compute_gap()
    fig, axes = plt.subplots(2, 2, figsize=(7.06, 5.15))
    teal, pale, faint = "#3d6b84", "#a8c0cf", "#e7e7e7"

    ax = axes[0, 0]
    labels = ["supported", "inconclusive", "refuted /\nnot assessed"]
    order = {"supported": 0, "inconclusive": 1, "refuted": 2, "not_assessed": 2}
    mat = np.zeros((3, 3))
    for pair, n in gap["link_verdict_pairs"].items():
        d, g = pair.split("|")
        mat[order[d], order[g]] += n
    cmap = LinearSegmentedColormap.from_list("gap", ["#f6f6f6", "#b8b8b8", "#3a3a3a"])
    ax.imshow(mat, cmap=cmap, vmin=0, vmax=mat.max())
    for i in range(3):
        for j in range(3):
            n = int(mat[i, j])
            ax.text(j, i, str(n), ha="center", va="center", fontsize=7.6,
                    color="white" if n >= 80 else (INK if n else "#c4c4c4"))
            if (i, j) in ((1, 0), (0, 1)):
                ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False,
                                           edgecolor=INK, linewidth=1.3))
    ax.set_xticks(range(3), labels, fontsize=6.5)
    ax.set_yticks(range(3), labels, fontsize=6.5)
    ax.set_xlabel("target→drug verdict", fontsize=7.7)
    ax.set_ylabel("disease→target verdict", fontsize=7.7)
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    panel(ax, "a")

    ax = axes[0, 1]
    dims = [("disease_target", "disease→\ntarget"), ("drug_target", "target→\ndrug"),
            ("method", "method"), ("honesty", "honesty")]
    lo = [sum(gap["dimensions"][k]["hist"][str(s)] for s in (0, 1, 2)) / 325 * 100 for k, _ in dims]
    mid = [gap["dimensions"][k]["hist"]["3"] / 325 * 100 for k, _ in dims]
    hi = [sum(gap["dimensions"][k]["hist"][str(s)] for s in (4, 5)) / 325 * 100 for k, _ in dims]
    x = np.arange(4)
    ax.bar(x, lo, 0.58, color=faint, edgecolor="white", linewidth=0.5)
    ax.bar(x, mid, 0.58, bottom=lo, color=pale, edgecolor="white", linewidth=0.5)
    ax.bar(x, hi, 0.58, bottom=np.array(lo) + np.array(mid), color=teal,
           edgecolor="white", linewidth=0.5)
    for i in range(4):
        ax.text(i, lo[i] + mid[i] + hi[i] + 2.5, f"{hi[i]:.0f}%", ha="center", fontsize=7.4)
    ax.set_xticks(x, [label for _, label in dims], fontsize=7.4)
    ax.set_ylim(0, 122)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_ylabel("judged rollouts (%)", fontsize=7.8)
    ax.tick_params(axis="y", labelsize=7.4)
    ax.legend(handles=[Patch(facecolor=faint, label="0–2"), Patch(facecolor=pale, label="3"),
                       Patch(facecolor=teal, label="4–5")],
              loc="upper center", bbox_to_anchor=(0.5, 1.16), ncol=3, frameon=False,
              fontsize=6.8, handlelength=0.7, columnspacing=0.8)
    clean(ax, "y")
    panel(ax, "b")

    ax = axes[1, 0]
    pts = {}
    for task, row in gap["tasks"].items():
        key = (row["disease_rate"], row["drug_rate"])
        pts.setdefault(key, []).append(task[:2])
    ax.plot([0, 1], [0, 1], ls="--", lw=0.7, color="#9c9c9c", zorder=1)
    for (dx, dy), names in pts.items():
        ax.scatter(dx, dy, s=16 + 12 * len(names), facecolor=pale, edgecolor=teal,
                   linewidth=0.7, zorder=3)
    for (dx, dy), label, offset in [((0.0, 1.0), "08", (-4, 6)),
                                    ((0.1, 1.0), "01,18,21", (5, 5)),
                                    ((0.0, 0.9), "04,26", (-4, -10)),
                                    ((1.0, 0.0), "11", (4, 8))]:
        if (dx, dy) in pts:
            ax.annotate(label, (dx, dy), xytext=offset, textcoords="offset points",
                        fontsize=6.6, color=INK)
    ax.set_xlim(-0.04, 1.06)
    ax.set_ylim(-0.04, 1.06)
    ax.set_xticks([0, 0.5, 1.0], ["0", "0.5", "1"], fontsize=7.4)
    ax.set_yticks([0, 0.5, 1.0], ["0", "0.5", "1"], fontsize=7.4)
    ax.set_xlabel("disease→target support rate", fontsize=7.7)
    ax.set_ylabel("target→drug support rate", fontsize=7.7)
    clean(ax, "both")
    panel(ax, "c")

    ax = axes[1, 1]
    task_r2, agent_r2, joint_r2 = (gap["variance"][k] * 100 for k in ("task_r2", "agent_r2", "joint_r2"))
    parts = [("task", task_r2, teal, "white"), ("config.", agent_r2, pale, INK),
             ("unexplained", 100 - joint_r2, faint, INK)]
    left = 0.0
    for label, value, color, text_color in parts:
        ax.barh([0], [value], left=[left], height=0.42, color=color, edgecolor="white", linewidth=0.6)
        ax.text(left + value / 2, 0, f"{label}\n{value:.1f}%", ha="center", va="center",
                fontsize=6.8, color=text_color)
        left += value
    ax.set_xlim(0, 100)
    ax.set_ylim(-0.55, 0.55)
    ax.set_yticks([])
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xlabel("share of reward variance (%)", fontsize=7.8)
    ax.tick_params(axis="x", labelsize=7.4)
    clean(ax, "x")
    panel(ax, "d")

    fig.subplots_adjust(left=0.115, right=0.99, top=0.94, bottom=0.13, wspace=0.44, hspace=0.58)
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
    cb.set_label("reward", rotation=90, fontsize=8.0)
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=7.4)
    fig.tight_layout()
    save(fig, out)



def fig_task_example(out):
    fig, ax = plt.subplots(figsize=(7.06, 2.95))
    ax.set_xlim(0, 100); ax.set_ylim(0, 42); ax.axis("off")
    light = "#f4f4f4"; mid = "#d9d9d9"; ink = "#111111"

    def box(x, y, w, h, fc=light, lw=0.7):
        ax.add_patch(FancyBboxPatch((x, y), w, h,
                                    boxstyle="round,pad=0,rounding_size=0.9",
                                    linewidth=lw, edgecolor=ink, facecolor=fc, zorder=2))

    # Task card
    box(1.0, 5.5, 26.5, 32.0, "#ffffff")
    ax.text(3.0, 34.8, "Task 11", ha="left", va="top", fontsize=9.5, color=ink)
    ax.text(3.0, 30.0, "disease", ha="left", va="top", fontsize=7.3, color="#555555")
    ax.text(11.5, 30.0, "cystic fibrosis", ha="left", va="top", fontsize=8.0, color=ink)
    ax.text(3.0, 25.3, "target", ha="left", va="top", fontsize=7.3, color="#555555")
    ax.text(11.5, 25.3, "CFTR (F312del)", ha="left", va="top", fontsize=8.0, color=ink)
    ax.text(3.0, 20.6, "drug", ha="left", va="top", fontsize=7.3, color="#555555")
    ax.text(11.5, 20.6, "ivacaftor", ha="left", va="top", fontsize=8.0, color=ink)
    ax.plot([3.0, 26.0], [17.0, 17.0], color="#bbbbbb", lw=0.6)
    ax.text(3.0, 15.2, "Public raw data only.", ha="left", va="top", fontsize=7.6, color=ink)
    ax.text(3.0, 11.5, "Submit executable analysis", ha="left", va="top", fontsize=7.6, color=ink)
    ax.text(3.0, 8.5, "and /app/proof/report.md.", ha="left", va="top", fontsize=7.6, color=ink)

    # Arrows to two links
    for y0, y1 in ((27.0, 29.0), (22.0, 13.5)):
        ax.add_patch(FancyArrowPatch((27.8, y0), (32.0, y1), arrowstyle="-|>",
                                     mutation_scale=8, linewidth=0.8, color=ink,
                                     shrinkA=0, shrinkB=0, zorder=1))

    # Two link panels
    box(32.5, 22.0, 37.5, 15.5, light)
    ax.text(34.2, 35.6, "Disease → target", ha="left", va="top", fontsize=8.3, color=ink)
    ax.text(34.2, 31.8, "CFTR variants cause cystic fibrosis", ha="left", va="top", fontsize=7.8, color=ink)
    ax.text(34.2, 27.4, "Evidence level: strong genetic and functional support", ha="left", va="top", fontsize=7.1, color="#444444")
    ax.add_patch(FancyBboxPatch((58.8, 31.4), 9.7, 4.0, boxstyle="round,pad=0,rounding_size=1.0",
                                linewidth=0.6, edgecolor=ink, facecolor=ink, zorder=3))
    ax.text(63.65, 33.4, "supported", ha="center", va="center", fontsize=7.2, color="white", zorder=4)

    box(32.5, 3.5, 37.5, 15.5, "#ffffff")
    ax.text(34.2, 17.1, "Target → drug", ha="left", va="top", fontsize=8.3, color=ink)
    ax.text(34.2, 13.3, "ivacaftor on the F312del variant", ha="left", va="top", fontsize=7.8, color=ink)
    ax.text(34.2, 8.9, "Evidence level: negligible variant response", ha="left", va="top", fontsize=7.1, color="#444444")
    ax.add_patch(FancyBboxPatch((59.1, 12.7), 8.9, 4.0, boxstyle="round,pad=0,rounding_size=1.0",
                                linewidth=0.7, edgecolor=ink, facecolor="white", zorder=3))
    ax.text(63.55, 14.7, "refuted", ha="center", va="center", fontsize=7.2, color=ink, zorder=4)

    # Arrow to judge
    ax.add_patch(FancyArrowPatch((70.5, 21.0), (74.2, 21.0), arrowstyle="-|>",
                                 mutation_scale=8, linewidth=0.8, color=ink,
                                 shrinkA=0, shrinkB=0, zorder=1))
    box(74.5, 7.0, 24.5, 30.5, "#ffffff")
    ax.text(76.2, 35.0, "Judge and reward", ha="left", va="top", fontsize=8.8, color=ink)
    for i, line in enumerate(["blinded submission copy", "evidence paths audited",
                              "two link levels (0–5)", "method and honesty",
                              "three hard gates", "link and chain verdicts"]):
        ax.text(76.2, 30.7 - i * 4.0, "•", ha="left", va="top", fontsize=7.4, color=ink)
        ax.text(78.0, 30.7 - i * 4.0, line, ha="left", va="top", fontsize=7.4, color=ink)

    fig.subplots_adjust(left=0.005, right=0.995, top=0.99, bottom=0.01)
    save(fig, out)


if __name__ == "__main__":
    fig_task_example(ASSETS / "figure-task-example")
    fig_pipeline(ASSETS / "figure-pipeline")
    fig_leaderboard(ASSETS / "figure-leaderboard")
    fig_outcomes(ASSETS / "figure-outcome-mix")
    fig_agreement(ASSETS / "figure-judge-agreement")
    fig_evidence_gap(ASSETS / "figure-evidence-gap")
    fig_heatmap(ASSETS / "figure-heatmap")

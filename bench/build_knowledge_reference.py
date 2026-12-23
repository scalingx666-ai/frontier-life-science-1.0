#!/usr/bin/env python3
"""Build per-task V9 judge reference files from docs/FLS_33_Task_Knowledge_Base.md."""
from __future__ import annotations
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
KB = ROOT / "docs" / "FLS_33_Task_Knowledge_Base.md"
TASKS = sorted(p for p in ROOT.iterdir() if p.is_dir() and p.name[:2].isdigit())
assert len(TASKS) == 33, len(TASKS)

text = KB.read_text(encoding="utf-8")
leg_start = text.find("**Evidence-grade legend used in this document**")
leg_end = text.find("**Suggested scoring interpretation for Freehand George.**", leg_start)
assert leg_start >= 0 and leg_end > leg_start
legend = text[leg_start:leg_end].strip()
legend = legend.replace("**Evidence-grade legend used in this document**", "## Evidence-grade legend (reference only)")

def task_section(n: str) -> str:
    m = re.search(r"^## Task " + re.escape(n) + r" — .*$", text, re.M)
    if not m:
        raise RuntimeError(f"missing task {n}")
    start = m.start()
    end = text.find("\n---\n", start)
    if end < 0:
        end = len(text)
    body = text[start:end].strip()
    # drop duplicated task prompt block
    body = re.sub(r"\n### Prompt claim being evaluated \(from task instruction\)\n.*?(?=\n### )", "\n", body, flags=re.S)
    # drop delivery/reference-link clutter that should never be cited by judge
    lines = []
    skip_refs = False
    for line in body.splitlines():
        if line.startswith("### Key references and data links"):
            lines.append("### Key references (background only; never cite as evidence)")
            continue
        if line.startswith("- **Database links:**") or line.startswith("- **Europe PMC hit counts"):
            continue
        if "Judge should reward" in line or line.strip().startswith("- Judge should"):
            continue
        # strip markdown links and bare URLs -> plain text to avoid tempting judge to cite URLs
        line = re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", line)
        line = re.sub(r"\s*https?://\S+", "", line)
        line = re.sub(r"Wikipedia:\s*\|", "Wikipedia |", line)
        line = re.sub(r"Wikipedia:\s*$", "Wikipedia", line)
        line = line.rstrip()
        if re.fullmatch(r"\s*-\s*\*\*Source:\*\*\s*", line):
            continue
        lines.append(line)
    return "\n".join(lines).strip()

for task in TASKS:
    n = task.name[:2]
    header = (
        f"# Task {n} — judge-only reference knowledge\n\n"
        "This reference is calibration material only. It is not a submission artefact, "
        "not evidence, and must never be cited in an evidence list (no paths, URLs or PMIDs from this file). "
        "Grade only the submitted artefacts and apply the hard gates on the submission's own analysis.\n\n"
    )
    body = header + legend + "\n\n## Task-specific knowledge\n\n" + task_section(n) + "\n"
    out = task / "tests" / "knowledge_reference.md"
    out.write_text(body, encoding="utf-8")
    print(n, len(body), out.relative_to(ROOT))

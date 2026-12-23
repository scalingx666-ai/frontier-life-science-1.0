# Running the judge with the task knowledge base

Each task in Frontier Life Science Bench 1.0 ships a **judge-only** calibration
file at `<task>/tests/knowledge_reference.md`. It is generated from the curated
33-task knowledge base `docs/FLS_33_Task_Knowledge_Base.md` and is used only
inside the verifier container. It is never installed in the agent image, never
shown to the solver, and never treated as submission evidence.

## What is in the knowledge base

- `docs/FLS_33_Task_Knowledge_Base.md` — the source knowledge base: a summary
  table for all 33 tasks, evidence-grade legend, per-task identifiers, disease
  and target biology, pharmacology and structural anchors, clinical-trial and
  approval status, quantitative anchors, background references and known traps.
- `bench/build_knowledge_reference.py` — turns the source document into one
  compact `<task>/tests/knowledge_reference.md` per task (roughly 10–13 KB).
  It strips bare URLs, duplicated task-prompt blocks and judge-directive lines.
- `<task>/tests/knowledge_reference.md` — the verifier-only reference injected
  into the FreeHand prompt for that task.
- `<task>/tests/Dockerfile` — copies the reference into the verifier image as
  `/tests/knowledge_reference.md`.
- `<task>/tests/verify/run.py` — requires `knowledge_reference.md` (fails if it
  is missing) and passes it to `FreehandJudge.evaluate(..., reference=...)`.
- `<task>/tests/verify/freehand_judge.py` — places the reference in a
  “JUDGE-ONLY REFERENCE KNOWLEDGE (calibration only; NOT evidence; NOT citable)”
  block. The prompt requires the judge to:
  - use the reference only to calibrate evidence strength and spot factual errors;
  - never inherit a reference evidence grade as the submission's score or verdict;
  - cite only real files under `/app` (never a reference path, URL, PMID or DOI);
  - fire `answer_lookup` if the submission's own evidence chain relies on the
    reference or another ready-made conclusion instead of its executed analysis.

The prompt and verdict record keep the audit trail: `protocol_version="v9"`,
`reference_chars`, `reference_sha256`, `prompt_sha256`, `blinded=true`,
`evidence_audit`, and `reward_version="v9"`.

## Rebuild the per-task references

After editing `docs/FLS_33_Task_Knowledge_Base.md` or the task set, run:

```bash
python3 bench/build_knowledge_reference.py
python3 -m unittest discover -s bench -p 'test_*.py'
```

The test suite checks that every task has a reference, that it starts with the
calibration-only header, contains no bare URLs or judge directives, is copied by
the task Dockerfile, and is required/injected by `run.py`. Rebuild all 33 files
at once; the shared verifier files are byte-identical across tasks.

## Run the judge on one published rollout

The official score recipe is the per-task verifier container: the knowledge
reference is already baked into the image, and the verifier's egress is
allowlisted to the judge endpoint. From the repository root:

```bash
# 1. Build the verifier image for the task (task 30 shown as an example)
docker build -t fls-verify-30 30-pkd-pklr-mitapivat/tests

# 2. Reconstruct the Harbor layout from a published rollout bundle
R=rollouts/doubao/30-pkd-pklr-mitapivat__eTgfim8
S=$(mktemp -d)
mkdir -p "$S/app/proof" "$S/app/analysis" "$S/logs/agent"
cp "$R/report.md" "$S/app/proof/"
cp "$R/trajectory.json" "$S/logs/agent/"
cp -R "$R/code/." "$S/app/analysis/"

# 3. Run the verifier with judge credentials injected from the environment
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

The same image works under Harbor; `task.toml` already sets the V9 defaults
(`JUDGE_MODEL=deepseek-v4-1-flash-1214-261214`,
`JUDGE_BASE_URL=https://ark.cn-beijing.volces.com/api/v3`,
`allowed_hosts=["ark.cn-beijing.volces.com"]`). Provide `JUDGE_API_KEY` through
the environment or `--verifier-env`; never bake credentials into an image or the
repository. The returned `score_breakdown.json` records the reference hash under
`judge.reference_sha256` / `judge_reference_sha256`.

## Use your own knowledge base or a new task

1. Keep the source knowledge in `docs/` (or your own file) and generate
   `<task>/tests/knowledge_reference.md`, or write the file directly with:
   - a calibration-only header (not evidence, not citable);
   - the evidence-grade legend (STRONG / MODERATE / WEAK / UNSUPPORTED);
   - disease, target and drug identifiers;
   - disease→target and target→drug evidence anchors and known traps;
   - clinical-trial/approval status and background references (marked
     background only; never as evidence).
2. Do **not** put the reference in `environment/`, `instruction.md`, the agent
   image, or any path visible to the solver. It belongs only under
   `tests/` and the verifier image.
3. Add `COPY knowledge_reference.md /tests/knowledge_reference.md` to
   `<task>/tests/Dockerfile` and copy the canonical shared `tests/verify/*`
   files from another task.
4. Run the unit tests and the `--no-judge` contract check:

```bash
python3 -m compileall -q bench */tests/verify
python3 -m unittest discover -s bench -p 'test_*.py'
(cd <task>/tests && python3 -m verify.run --workspace <app> --logs <logs> --tests . --no-judge)
```

The verifier will refuse to grade if `knowledge_reference.md` is missing or
empty, so a missing reference cannot silently fall back to an uncalibrated judge.

## Check a reported V9 score

```bash
python3 results/deepseek-judge-v9-20261223/check_results.py
```

This recomputes all 330 V9 rewards, dimensions, gates, outcome flags and evidence
audits without calling a model, using the pinned snapshot in
`results/verify_v9/`.

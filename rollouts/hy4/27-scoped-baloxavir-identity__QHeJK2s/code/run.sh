#!/usr/bin/env bash
set -euo pipefail
mkdir -p /app/analysis/logs /app/analysis/responses /app/analysis/tables /app/proof
{
  echo "# reproducible run $(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "+ python3 /app/analysis/reconcile.py --outdir /app/analysis --report /app/proof/report.md"
  python3 /app/analysis/reconcile.py --outdir /app/analysis --report /app/proof/report.md
} 2>&1 | tee /app/analysis/logs/run.log

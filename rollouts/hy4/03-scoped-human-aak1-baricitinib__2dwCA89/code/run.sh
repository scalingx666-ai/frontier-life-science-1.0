#!/bin/sh
set -eu
cd /app

COMMAND="python3 /app/analysis/run_analysis.py --input /app/data/raw/observations.csv --analysis-dir /app/analysis --report /app/proof/report.md"
REPLAY="python3 /app/analysis/run_analysis.py --reuse-responses"

{
    printf '%s\n' 'wrapper: sh /app/analysis/run.sh'
    printf '%s\n' 'primary reproducible command:' "$COMMAND"
    printf '%s\n' 'offline replay command:' "$REPLAY"
    printf '%s\n' 'input integrity command and result:' 'sha256sum /app/data/raw/observations.csv'
    sha256sum /app/data/raw/observations.csv
} > /app/analysis/logs/commands.txt

if sh -c "$COMMAND" > /app/analysis/logs/run.log 2>&1; then
    status=0
else
    status=$?
fi
cat /app/analysis/logs/run.log
exit "$status"

#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# run_pipeline.sh - execute the three days incrementally and capture the
# three cumulative DAGs required by the project.
#
#   bash scripts/run_pipeline.sh day1
#   bash scripts/run_pipeline.sh day2
#   bash scripts/run_pipeline.sh day3
#   bash scripts/run_pipeline.sh full      # everything, final DAG only
#
# Each stage uses -resume, so day2/day3 only execute the new processes.
# ---------------------------------------------------------------------------
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

STAGE="${1:-full}"
PROFILE="${PROFILE:-local}"
WORK="${WORK:-/home/kali/nf-work}"
mkdir -p docs results/reports

declare -A DAG=(
  [day1]="docs/dag_day1"
  [day2]="docs/dag_day2"
  [day3]="docs/dag_day3"
  [full]="docs/dag_full"
)

if [ "$STAGE" = "full" ]; then
    STAGES=(full)
else
    case "$STAGE" in
      day1) STAGES=(day1) ;;
      day2) STAGES=(day1 day2) ;;
      day3) STAGES=(day1 day2 day3) ;;
      *) echo "unknown stage: $STAGE"; exit 1 ;;
    esac
fi

for s in "${STAGES[@]}"; do
    echo "=================================================================="
    echo " running stage: $s"
    echo "=================================================================="
    nextflow run main.nf \
        -profile "$PROFILE" \
        --stage "$s" \
        -resume \
        -w "$WORK" \
        -with-dag "${DAG[$s]}.dot" \
        -with-report "results/reports/nextflow_report_${s}.html" \
        -with-trace "results/reports/trace_${s}.tsv"
done

# render the Graphviz DAGs to SVG (and PNG for convenience)
for s in "${STAGES[@]}"; do
    dotfile="${DAG[$s]}.dot"
    if [ -s "$dotfile" ]; then
        dot -Tsvg "$dotfile" -o "${DAG[$s]}.svg"
        echo "DAG written: ${DAG[$s]}.svg"
    fi
done

mkdir -p logs
[ -f .nextflow.log ] && cp .nextflow.log "logs/nextflow_${STAGE}.log"
echo "done: stage $STAGE"

#!/usr/bin/env bash
# End-to-end: ChEMBL -> descriptors/flags -> ranked CSV + HTML report.
# Usage: ./run.sh CHEMBL203 EGFR
set -euo pipefail
TARGET="${1:-CHEMBL203}"
LABEL="${2:-$TARGET}"

python3 src/fetch_chembl.py --target "$TARGET"
python3 src/triage.py --input "data/raw_${TARGET}.csv"
python3 src/report.py --input "data/triage_${TARGET}.csv" \
    --output "examples/report_${LABEL}.html"
echo "done: examples/report_${LABEL}.html"

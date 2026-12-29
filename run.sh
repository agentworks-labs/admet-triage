#!/usr/bin/env bash
# End-to-end: ChEMBL -> descriptors/flags -> ranked CSV + HTML report.
# Usage: ./run.sh CHEMBL203 EGFR            # IC50, the default assay readout
#        ./run.sh CHEMBL217 DRD2 Ki         # aminergic GPCRs are measured by Ki
set -euo pipefail
TARGET="${1:-CHEMBL203}"
LABEL="${2:-$TARGET}"
ACTIVITY="${3:-IC50}"
# Pinned: the worked examples in the README are 2,000-measurement runs, and a
# different row budget gives a different molecule set, so the numbers would drift.
MAX_ROWS="${MAX_ROWS:-2000}"

python3 src/fetch_chembl.py --target "$TARGET" --activity-type "$ACTIVITY" \
    --max-rows "$MAX_ROWS"
python3 src/triage.py --input "data/raw_${TARGET}.csv"
python3 src/report.py --input "data/triage_${TARGET}.csv" \
    --output "examples/report_${LABEL}.html" \
    --top-csv "examples/triage_${LABEL}_top25.csv"
echo "done: examples/report_${LABEL}.html"

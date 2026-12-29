#!/usr/bin/env bash
# End-to-end: ChEMBL -> descriptors/flags -> ranked CSV + HTML report.
# Usage: ./run.sh CHEMBL203 EGFR
set -euo pipefail
TARGET="${1:-CHEMBL203}"
LABEL="${2:-$TARGET}"

# Pinned: the worked example in README.md is a 2,000-measurement run. Taking
# fetch_chembl.py's 4,000-row default here silently produces a different set
# (2,783 molecules for EGFR), so the documented numbers stop reproducing.
python3 src/fetch_chembl.py --target "$TARGET" --max-rows 2000
python3 src/triage.py --input "data/raw_${TARGET}.csv"
python3 src/report.py --input "data/triage_${TARGET}.csv" \
    --output "examples/report_${LABEL}.html"
echo "done: examples/report_${LABEL}.html"

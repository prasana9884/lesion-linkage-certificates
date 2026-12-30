#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1
mkdir -p results
build/primitives > results/Primitive_checks.json
python3 -B tests/qualify.py
python3 -B tests/logic.py
for f in expected/*; do cmp "$f" "results/$(basename "$f")"; done
echo "PASS. Five analytic outputs agree with their frozen records."

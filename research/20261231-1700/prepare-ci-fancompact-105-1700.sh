#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
bash research/20261231-1700/prepare-ci-yaws-105-1700.sh
mkdir -p ../grid1700
python research/20261231-1700/compact-fans1700.py
python research/20261231-1700/prepare-fancompact-actual1700.py
python - <<'PY2'
import json
a=json.load(open('../grid1400/actual-fancompact-105-1700/manifest.json'));b=json.load(open('research/20261231-1700/fancompact-105-manifest1700.json'));assert a==b
PY2

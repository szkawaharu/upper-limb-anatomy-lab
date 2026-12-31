#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
bash research/20261231-1700/prepare-ci-fancompact-105-1700.sh
mkdir -p ../grid1730
python research/20261231-1730/compact-upper-fans1730.py
python research/20261231-1730/prepare-dual-compact-actual1730.py
python - <<'PY'
import json
a=json.load(open('../grid1400/actual-dualcompact-105-1730/manifest.json'));b=json.load(open('research/20261231-1730/dualcompact-105-manifest1730.json'));assert a==b
PY

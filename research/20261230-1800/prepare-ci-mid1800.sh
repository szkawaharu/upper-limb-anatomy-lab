#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
bash work0700/repo/research/20261230-1730/prepare-ci0751730.sh
mkdir -p work1800render
cp work0700/repo/research/20261230-1800/{restore-mid1800.py,eval-render-mid1800.py,prepare-display-mid1800.py,actual-hook-mid1800.js} work1800render/
python work1800render/restore-mid1800.py work0700/repo/research/20261230-1800
for m in fixed slide;do python work1800render/eval-render-mid1800.py .6875 "$m" & done;wait
python work1800render/prepare-display-mid1800.py

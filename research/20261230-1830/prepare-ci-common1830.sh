#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
bash work0700/repo/research/20261230-1800/prepare-ci-mid1800.sh
mkdir -p work1830render
cp work0700/repo/research/20261230-1830/{prepare-display-common1830.py,actual-hook-common1830.js} work1830render/
python work0700/repo/research/20261230-1800/restore-research1800.py work0700/repo/research/20261230-1800 work1830render/recovery
python work0700/repo/research/20261230-1800/restore-bridge1800.py work0700/repo/research/20261230-1800
cp work1830render/recovery/work1800lower/disjunctive-*0.5625*.npz work1730adaptexact/
cp work1800bridge/pack/restored/disjunctive-*0.625*.npz work1730adaptexact/
for a in .5625 .625;do for m in fixed slide;do python work1800render/eval-render-mid1800.py "$a" "$m" &done;done;wait
python work1830render/prepare-display-common1830.py

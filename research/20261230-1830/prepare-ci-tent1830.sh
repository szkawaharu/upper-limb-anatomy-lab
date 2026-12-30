#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
bash work0700/repo/research/20261230-1730/prepare-ci0751730.sh
mkdir -p work1830tent
R=work0700/repo/research/20261230-1830
cp "$R"/{restore-fields1830.py,eval-render-tent1830.py,prepare-display-tent1830.py,actual-hook-tent1830.js} work1830tent/
python work1830tent/restore-fields1830.py "$R" work1830tent/recovery
cp work1830tent/recovery/work1830fit/disjunctive-*0.8125*.npz work1730adaptexact/
for m in fixed slide;do python work1830tent/eval-render-tent1830.py .8125 "$m" "$R" &done;wait
python work1830tent/prepare-display-tent1830.py

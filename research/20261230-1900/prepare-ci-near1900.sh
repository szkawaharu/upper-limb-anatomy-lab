#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
bash work0700/repo/research/20261230-1830/prepare-ci-tent1830.sh
mkdir -p work1900render
R=work0700/repo/research/20261230-1900
cp "$R"/{prepare-display-near1900.py,actual-hook-near1900.js} work1900render/
Q=work0700/repo/research/20261230-1830
python "$Q"/restore-intermediate1830.py "$Q" work1900render/recovery
cp work1900render/recovery/work1830small/disjunctive-*0.*.npz work1730adaptexact/
for a in .765625 .78125 .796875;do
  mkdir -p "work1900render/delta-$a"
  for m in fixed slide;do cp "$R/vertex-delta-$a-$m.npz" "work1900render/delta-$a/vertex-delta-$m.npz";done
  for m in fixed slide;do python work1830tent/eval-render-tent1830.py "$a" "$m" "work1900render/delta-$a" &done;wait
done
python work1900render/prepare-display-near1900.py

#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
bash work0700/repo/research/20261230-1830/prepare-ci-tent1830.sh
mkdir -p work1930render
R=work0700/repo/research/20261230-1930
Q=work0700/repo/research/20261230-1900
cp "$R"/{prepare-display-high1930.py,actual-hook-high1930.js} work1930render/
python "$Q"/restore-advance1900.py "$Q" work1930render/recovery
python "$R"/restore-midpoint1930.py "$R" work1930render/recovery
for m in fixed slide;do
  if [ "$m" = fixed ];then tag=disjunctive;else tag=minslack;fi
  for k in main local;do
    cp "work1930render/recovery/work1900advance/$tag-field-$m-0.84375-$k.npz" "work1730adaptexact/disjunctive-field-$m-0.84375-$k.npz"
    cp "work1930render/recovery/work1930advance/midpoint-field-$m-0.828125-$k.npz" "work1730adaptexact/disjunctive-field-$m-0.828125-$k.npz"
  done
  cp "work1930render/recovery/work1900advance/$tag-fine-$m-0.84375.npz" "work1730adaptexact/disjunctive-fine-$m-0.84375.npz"
  cp "work1930render/recovery/work1930advance/midpoint-fine-$m-0.828125.npz" "work1730adaptexact/disjunctive-fine-$m-0.828125.npz"
done
for a in .828125 .84375;do
  mkdir -p "work1930render/delta-$a"
  for m in fixed slide;do cp "$R/vertex-delta-$a-$m.npz" "work1930render/delta-$a/vertex-delta-$m.npz";done
  for m in fixed slide;do python work1830tent/eval-render-tent1830.py "$a" "$m" "work1930render/delta-$a" &done;wait
done
python work1930render/prepare-display-high1930.py

#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
bash work0700/repo/research/20261230-1730/prepare-ci0751730.sh
mkdir -p work2000render
R=work0700/repo/research/20261230-2000
Q=work0700/repo/research/20261230-1930
T=work0700/repo/research/20261230-1830
cp "$R"/{prepare-display-93752000.py,actual-hook-93752000.js} work2000render/
python "$Q"/restore-higher1930.py "$Q" work2000render/recovery
python "$Q"/restore-bonefix8751930.py "$Q" work2000render/recovery
python "$Q"/restore-later1930.py "$Q" work2000render/recovery
for a in .875 .9375;do
 mkdir -p "work2000render/delta-$a"
 for m in fixed slide;do
  if [ "$m" = fixed ];then tag=minslack;else tag=bonefix;fi
  p=work1930advance
  for k in main local;do cp "work2000render/recovery/$p/$tag-field-$m-0$a-$k.npz" "work1730adaptexact/disjunctive-field-$m-0$a-$k.npz";done
  cp "work2000render/recovery/$p/$tag-fine-$m-0$a.npz" "work1730adaptexact/disjunctive-fine-$m-0$a.npz"
  cp "$Q/vertex-delta-$a-$m.npz" "work2000render/delta-$a/vertex-delta-$m.npz"
 done
 for m in fixed slide;do python "$T/eval-render-tent1830.py" "$a" "$m" "work2000render/delta-$a" &done;wait
done
python work2000render/prepare-display-93752000.py

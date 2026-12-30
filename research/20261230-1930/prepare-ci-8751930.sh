#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
bash work0700/repo/research/20261230-1730/prepare-ci0751730.sh
mkdir -p work1930render875
R=work0700/repo/research/20261230-1930
Q=work0700/repo/research/20261230-1900
T=work0700/repo/research/20261230-1830
cp "$R"/{prepare-display-8751930.py,actual-hook-8751930.js} work1930render875/
python "$Q"/restore-advance1900.py "$Q" work1930render875/recovery
python "$R"/restore-higher1930.py "$R" work1930render875/recovery
python "$R"/restore-bonefix8751930.py "$R" work1930render875/recovery
for a in .84375 .875;do
 mkdir -p "work1930render875/delta-$a"
 for m in fixed slide;do
  if [ "$a" = .84375 ];then
   if [ "$m" = fixed ];then tag=disjunctive;else tag=minslack;fi
   p=work1900advance
  else
   p=work1930advance
   if [ "$m" = fixed ];then tag=minslack;else tag=bonefix;fi
  fi
  for k in main local;do cp "work1930render875/recovery/$p/$tag-field-$m-0$a-$k.npz" "work1730adaptexact/disjunctive-field-$m-0$a-$k.npz";done
  cp "work1930render875/recovery/$p/$tag-fine-$m-0$a.npz" "work1730adaptexact/disjunctive-fine-$m-0$a.npz"
  cp "$R/vertex-delta-$a-$m.npz" "work1930render875/delta-$a/vertex-delta-$m.npz"
 done
 for m in fixed slide;do python "$T/eval-render-tent1830.py" "$a" "$m" "work1930render875/delta-$a" &done;wait
done
python work1930render875/prepare-display-8751930.py

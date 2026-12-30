#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
R=work0700/repo/research/20261230-2000
T=work0700/repo/research/20261230-1830
bash "$R/prepare-ci-93752000.sh"
mkdir -p work2000renderhigh
cp "$R/prepare-display-high2000.py" work2000renderhigh/
python "$R/restore-high2000.py" "$R" work2000renderhigh/recovery
for a in 0.96875 1.0625;do
 mkdir -p "work2000renderhigh/delta-$a"
 for m in fixed slide;do
  tag=minslack
  if [ "$a" = 1.0625 ] && [ "$m" = slide ];then tag=bonefix;fi
  p=work2000advance
  for k in main local;do cp "work2000renderhigh/recovery/$p/$tag-field-$m-$a-$k.npz" "work1730adaptexact/disjunctive-field-$m-$a-$k.npz";done
  cp "work2000renderhigh/recovery/$p/$tag-fine-$m-$a.npz" "work1730adaptexact/disjunctive-fine-$m-$a.npz"
  cp "$R/vertex-delta-$a-$m.npz" "work2000renderhigh/delta-$a/vertex-delta-$m.npz"
 done
 pids=()
 for m in fixed slide;do python "$T/eval-render-tent1830.py" "$a" "$m" "work2000renderhigh/delta-$a" & pids+=("$!");done
 for pid in "${pids[@]}";do wait "$pid";done
done
python work2000renderhigh/prepare-display-high2000.py

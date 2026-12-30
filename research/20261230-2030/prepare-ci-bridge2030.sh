#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
R=work0700/repo/research/20261230-2030
Q=work0700/repo/research/20261230-2000
T=work0700/repo/research/20261230-1830
# Original common source partition and earlier validated source owner references.
bash work0700/repo/research/20261230-1730/prepare-ci0751730.sh
mkdir -p work2030renderbridge work2000render
cp "$R/prepare-display-bridge2030.py" work2030renderbridge/
cp "$Q/actual-hook-93752000.js" work2000render/
python "$Q/restore-high2000.py" "$Q" work2030renderbridge/recovery
python "$R/restore-bridge2030.py" "$R" work2030renderbridge/recovery
for a in 1 1.03125 1.0625;do
 mkdir -p "work2030renderbridge/delta-$a"
 for m in fixed slide;do
  p=work2000advance;tag=minslack;deltaR="$R"
  if [ "$a" = 1.03125 ];then p=work2030advance;tag=bridge;fi
  if [ "$a" = 1.0625 ];then deltaR="$Q";if [ "$m" = slide ];then tag=bonefix;fi;fi
  for k in main local;do cp "work2030renderbridge/recovery/$p/$tag-field-$m-$a-$k.npz" "work1730adaptexact/disjunctive-field-$m-$a-$k.npz";done
  cp "work2030renderbridge/recovery/$p/$tag-fine-$m-$a.npz" "work1730adaptexact/disjunctive-fine-$m-$a.npz"
  cp "$deltaR/vertex-delta-$a-$m.npz" "work2030renderbridge/delta-$a/vertex-delta-$m.npz"
 done
 pids=()
 for m in fixed slide;do python "$T/eval-render-tent1830.py" "$a" "$m" "work2030renderbridge/delta-$a" & pids+=("$!");done
 for p in "${pids[@]}";do wait "$p";done
done
python work2030renderbridge/prepare-display-bridge2030.py

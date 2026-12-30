#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
R=work0700/repo/research/20261230-2100
Q=work0700/repo/research/20261230-2000
bash work0700/repo/research/20261230-1730/prepare-ci0751730.sh
mkdir -p work2100render work2000render
cp "$R/prepare-display-forward2100.py" work2100render/
cp "$Q/actual-hook-93752000.js" work2000render/
python "$Q/restore-high2000.py" "$Q" work2100render/recovery
python "$R/restore-bridge2100.py" "$R" work2100render/recovery
python "$R/restore-forward2100.py" "$R" work2100render/recovery
for a in 1.0546875;do
 mkdir -p "work2100render/delta-$a"
 for m in fixed slide;do
  deltaR="$R"
  if [ "$a" = 1.0546875 ];then p=work2100advance;tag=bridge
  elif [ "$a" = 1.0625 ];then p=work2000advance;tag=minslack;deltaR="$Q";if [ "$m" = slide ];then tag=bonefix;fi
  else p=work2030fit;tag=minslack;if [ "$m" = slide ];then tag=bonefix;fi
  fi
  for k in main local;do cp "work2100render/recovery/$p/$tag-field-$m-$a-$k.npz" "work1730adaptexact/disjunctive-field-$m-$a-$k.npz";done
  cp "work2100render/recovery/$p/$tag-fine-$m-$a.npz" "work1730adaptexact/disjunctive-fine-$m-$a.npz"
  cp "$deltaR/vertex-delta-$a-$m.npz" "work2100render/delta-$a/vertex-delta-$m.npz"
 done
 pids=()
 for m in fixed slide;do python "$R/eval-render-tent2100.py" "$a" "$m" "work2100render/delta-$a" & pids+=("$!");done
 for p in "${pids[@]}";do wait "$p";done
done
python work0700/repo/research/20261230-2130/prepare-midpoint-display2130.py

#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
R=work0700/repo/research/20261230-2200
P=work0700/repo/research/20261230-2100
Q=work0700/repo/research/20261230-2000
S=work0700/repo/research/20261230-2130
bash work0700/repo/research/20261230-1730/prepare-ci0751730.sh
mkdir -p work2200render/recovery-old work2200render/recovery-higher work2200render/recovery-finish work2000render
cp "$Q/actual-hook-93752000.js" work2000render/
python "$P/restore-forward2100.py" "$P" work2200render/recovery-old
python "$S/restore-evidence2130.py" "$S" higher2130 work2200render/recovery-higher
python "$S/restore-evidence2130.py" "$S" finish2130 work2200render/recovery-finish
for a in 1.125 1.1875;do
 mkdir -p "work2200render/delta-$a"
 for m in fixed slide;do
  if [ "$a" = 1.125 ];then
   p=work2200render/recovery-old/work2030fit;tag=minslack;if [ "$m" = slide ];then tag=bonefix;fi
   for k in main local;do cp "$p/$tag-field-$m-$a-$k.npz" "work1730adaptexact/disjunctive-field-$m-$a-$k.npz";done
   cp "$p/$tag-fine-$m-$a.npz" "work1730adaptexact/disjunctive-fine-$m-$a.npz"
   cp "$P/vertex-delta-$a-$m.npz" "work2200render/delta-$a/vertex-delta-$m.npz"
  else
   p=work2200render/recovery-higher/work2130higher
   cp "$p/minslack-field-$m-$a-local.npz" "work1730adaptexact/disjunctive-field-$m-$a-local.npz"
   cp "$p/minslack-fine-$m-$a.npz" "work1730adaptexact/disjunctive-fine-$m-$a.npz"
   if [ "$m" = fixed ];then
    cp "$p/minslack-field-$m-$a-main.npz" "work1730adaptexact/disjunctive-field-$m-$a-main.npz"
    cp "$p/vertex-delta-$m.npz" "work2200render/delta-$a/vertex-delta-$m.npz"
   else
    p=work2200render/recovery-finish/work2130bonefix
    cp "$p/bonefix-field-$m-$a-main.npz" "work1730adaptexact/disjunctive-field-$m-$a-main.npz"
    cp "$p/vertex-delta-$m.npz" "work2200render/delta-$a/vertex-delta-$m.npz"
   fi
  fi
 done
 pids=()
 for m in fixed slide;do python "$P/eval-render-tent2100.py" "$a" "$m" "work2200render/delta-$a" & pids+=("$!");done
 for p in "${pids[@]}";do wait "$p";done
done
python "$R/prepare-display-pair2200.py"

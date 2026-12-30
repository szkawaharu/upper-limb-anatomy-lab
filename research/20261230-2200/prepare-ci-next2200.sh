#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
R=work0700/repo/research/20261230-2200
P=work0700/repo/research/20261230-2100
Q=work0700/repo/research/20261230-2000
S=work0700/repo/research/20261230-2130
bash work0700/repo/research/20261230-1730/prepare-ci0751730.sh
mkdir -p work2200rendernext/prior-higher work2200rendernext/prior-finish work2200rendernext/fields work2200rendernext/results work2000render
cp "$Q/actual-hook-93752000.js" work2000render/
python "$S/restore-evidence2130.py" "$S" higher2130 work2200rendernext/prior-higher
python "$S/restore-evidence2130.py" "$S" finish2130 work2200rendernext/prior-finish
python "$S/restore-evidence2130.py" "$R" fields2200 work2200rendernext/fields
python "$S/restore-evidence2130.py" "$R" results2200 work2200rendernext/results
for a in 1.1875 1.21875;do
 mkdir -p "work2200rendernext/delta-$a"
 for m in fixed slide;do
  if [ "$a" = 1.1875 ];then
   p=work2200rendernext/prior-higher/work2130higher
   cp "$p/minslack-field-$m-$a-local.npz" "work1730adaptexact/disjunctive-field-$m-$a-local.npz"
   cp "$p/minslack-fine-$m-$a.npz" "work1730adaptexact/disjunctive-fine-$m-$a.npz"
   if [ "$m" = fixed ];then
    cp "$p/minslack-field-$m-$a-main.npz" "work1730adaptexact/disjunctive-field-$m-$a-main.npz"
    cp "$p/vertex-delta-$m.npz" "work2200rendernext/delta-$a/vertex-delta-$m.npz"
   else
    p=work2200rendernext/prior-finish/work2130bonefix
    cp "$p/bonefix-field-$m-$a-main.npz" "work1730adaptexact/disjunctive-field-$m-$a-main.npz"
    cp "$p/vertex-delta-$m.npz" "work2200rendernext/delta-$a/vertex-delta-$m.npz"
   fi
  else
   p=work2200rendernext/fields/work2200next
   cp "$p/minslack-field-$m-$a-local.npz" "work1730adaptexact/disjunctive-field-$m-$a-local.npz"
   cp "$p/minslack-fine-$m-$a.npz" "work1730adaptexact/disjunctive-fine-$m-$a.npz"
   if [ "$m" = fixed ];then
    cp "$p/minslack-field-$m-$a-main.npz" "work1730adaptexact/disjunctive-field-$m-$a-main.npz"
    cp "work2200rendernext/results/work2200next/vertex-delta-$m.npz" "work2200rendernext/delta-$a/vertex-delta-$m.npz"
   else
    p=work2200rendernext/results/work2200bonefix
    cp "$p/bonefix-field-$m-$a-main.npz" "work1730adaptexact/disjunctive-field-$m-$a-main.npz"
    cp "$p/vertex-delta-$m.npz" "work2200rendernext/delta-$a/vertex-delta-$m.npz"
   fi
  fi
 done
 pids=()
 for m in fixed slide;do python "$P/eval-render-tent2100.py" "$a" "$m" "work2200rendernext/delta-$a" & pids+=("$!");done
 for p in "${pids[@]}";do wait "$p";done
done
python "$R/prepare-display-next2200.py"

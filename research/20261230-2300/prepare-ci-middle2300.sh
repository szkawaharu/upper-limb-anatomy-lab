#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
R=work0700/repo/research/20261230-2300
R0=work0700/repo/research/20261230-2230
P=work0700/repo/research/20261230-2100
S=work0700/repo/research/20261230-2130
bash work0700/repo/research/20261230-2200/prepare-ci-next2200.sh
mkdir -p work2300render/fields work2300render/results work2300render/delta-1.203125
python "$S/restore-evidence2130.py" "$R0" fields2230 work2300render/fields
python "$S/restore-evidence2130.py" "$R0" results2230 work2300render/results
A=work2300render/fields/work2230advance
for m in fixed slide;do
 for k in main local;do cp "$A/bridge-field-$m-1.203125-$k.npz" "work1730adaptexact/disjunctive-field-$m-1.203125-$k.npz";done
 cp "$A/bridge-fine-$m-1.203125.npz" "work1730adaptexact/disjunctive-fine-$m-1.203125.npz"
 d=work2300render/results/work2230a1_203125; if [ "$m" = fixed ];then d=work2300render/results/work2230alt1_203125;fi
 cp "$d/vertex-delta-$m.npz" "work2300render/delta-1.203125/vertex-delta-$m.npz"
done
pids=();for m in fixed slide;do python "$P/eval-render-tent2100.py" 1.203125 "$m" work2300render/delta-1.203125 & pids+=("$!");done
for p in "${pids[@]}";do wait "$p";done
python "$R/prepare-display-middle2300.py"

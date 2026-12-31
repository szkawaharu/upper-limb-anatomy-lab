#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
R=work0700/repo/research/20261231-0930
bash work0700/repo/research/20261231-0030/prepare-source-fast0030.sh
ROOT=work0000renderfast/recover;S=work0700/repo/research/20261230-2130
python "$S/restore-evidence2130.py" work0700/repo/research/20261231-0000 cycle0000 "$ROOT"
python "$ROOT/work0000archive/restore-aliases0000.py" "$ROOT"
python "$ROOT/work0000archive/xor-field0000.py" restore "$ROOT/work0000archive/xor-fields0000.zip" "$ROOT"
ln -s "$ROOT" lat-recover
python "$R/restore-fields0930.py" "$R" . work0930-field-recovery
# Exact independent chart evaluator reproduces source, split Float32 and decoded coordinates.
E=work0700/repo/research/20261230-2100
# That evaluator lives in previous durable cycle0000 archive, restored exactly.
EV="$ROOT/work0000advance/independent-eval2100.py"
pids=()
for a in 1.25 1.2578125 1.265625 1.2734375 1.28125;do
 for m in fixed slide;do
  if [[ "$a" == 1.2578125 || "$a" == 1.2734375 ]];then G=work0930advance;tag=bridge;de="$R/vertex-delta-$a-$m.npz";else G=work0930anchors;tag=anchor;de="$G/anchor-delta-$m-$a.npz";fi
  python "$EV" "$G" "$tag" "$m" "$a" "$de" "work1730adaptexact/pose-$a" &pids+=("$!")
 done
 # Limit memory to 2 independent chart processes.
 for p in "${pids[@]}";do wait "$p";done;pids=()
done
python "$R/prepare-display0930.py"

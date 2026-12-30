#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
R=work0700/repo/research/20261231-0000; H=work0700/repo/research/20261230-2330; P=work0700/repo/research/20261230-2100; S=work0700/repo/research/20261230-2130
bash "$H/prepare-ci-high2330.sh"
ROOT=work2300renderhigh/recover
python "$S/restore-evidence2130.py" "$H" cycle2330 "$ROOT"
python "$ROOT/work2330archive/restore-aliases2330.py" "$ROOT"
python "$ROOT/work2330archive/xor-field2330.py" restore "$ROOT/work2330archive/xor-fields2330.zip" "$ROOT"
mkdir -p work2330rendernext/delta-1.2265625
for m in fixed slide;do
 d=$ROOT/work2330advance
 for k in main local;do cp "$d/bridge-field-$m-1.2265625-$k.npz" "work1730adaptexact/disjunctive-field-$m-1.2265625-$k.npz";done
 cp "$d/bridge-fine-$m-1.2265625.npz" "work1730adaptexact/disjunctive-fine-$m-1.2265625.npz"
 cp "$ROOT/work2330mid/vertex-delta-$m.npz" "work2330rendernext/delta-1.2265625/vertex-delta-$m.npz"
done
pids=();for m in fixed slide;do python "$P/eval-render-tent2100.py" 1.2265625 "$m" work2330rendernext/delta-1.2265625 & pids+=("$!");done
for p in "${pids[@]}";do wait "$p";done
python "$R/prepare-display-mid0000.py"

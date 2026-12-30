#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
R=work0700/repo/research/20261230-2330; H=work0700/repo/research/20261230-2300; P=work0700/repo/research/20261230-2100; S=work0700/repo/research/20261230-2130; R0=work0700/repo/research/20261230-2230
bash work0700/repo/research/20261230-2200/prepare-ci-next2200.sh
mkdir -p work2300renderhigh/recover work2300renderhigh/delta-1.234375
python "$S/restore-evidence2130.py" "$R0" fields2230 work2300renderhigh/recover
python "$S/restore-evidence2130.py" "$H" higher2300 work2300renderhigh/recover
python work2300renderhigh/recover/work2300archive/sparse-field2300.py restore work2300renderhigh/recover/work2300archive/sparse-field2300.json work2300renderhigh/recover
for m in fixed slide;do
 d=work2300renderhigh/recover/work2300fit; if [ "$m" = slide ];then d=work2300renderhigh/recover/work2300transport;fi
 for k in main local;do cp "$d/minslack-field-$m-1.234375-$k.npz" "work1730adaptexact/disjunctive-field-$m-1.234375-$k.npz";done
 cp "$d/minslack-fine-$m-1.234375.npz" "work1730adaptexact/disjunctive-fine-$m-1.234375.npz"
 cp "$d/vertex-delta-$m.npz" "work2300renderhigh/delta-1.234375/vertex-delta-$m.npz"
done
pids=();for m in fixed slide;do python "$P/eval-render-tent2100.py" 1.234375 "$m" work2300renderhigh/delta-1.234375 & pids+=("$!");done
for p in "${pids[@]}";do wait "$p";done
python "$R/prepare-display-high2330.py"

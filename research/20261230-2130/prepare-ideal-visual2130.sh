#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
R=work0700/repo/research/20261230-2130
Q=work0700/repo/research/20261230-2100
T=work0700/repo/research/20261230-2030
bash "$R/prepare-midpoint-ci2130.sh"
mkdir -p work1300/results
cp "$R"/low-grid-owner-*.npz work1300/results/
mkdir -p work2130visualci/recovery work2000advance work2030advance work2100advance work2100interp work2100idealruntime work2030a1_046875 work2030linearfix work2000h106disj work2000bonefix106
ln -s "$(realpath work1730adaptexact/expanded-source)" work2000advance/expanded-source
python "$T/restore-bridge2030.py" "$T" work2130visualci/recovery
for m in fixed slide;do
 tag=minslack;if [ "$m" = slide ];then tag=bonefix;fi
 for k in main local;do
  cp "work2130visualci/recovery/work2030advance/bridge-field-$m-1.046875-$k.npz" work2030advance/
  cp "work2100render/recovery/work2000advance/$tag-field-$m-1.0625-$k.npz" work2000advance/
 done
 cp "work2130visualci/recovery/work2030advance/bridge-fine-$m-1.046875.npz" work2030advance/
 cp "work2100render/recovery/work2000advance/$tag-fine-$m-1.0625.npz" work2000advance/
 cp "work2100render/recovery/work2100advance/bridge-field-$m-1.0546875-main.npz" work2100advance/
 if [ "$m" = fixed ];then a=work2030a1_046875;b=work2000h106disj;else a=work2030linearfix;b=work2000bonefix106;fi
 cp "$R/lower-1.046875-delta-$m.npz" "$a/vertex-delta-$m.npz"
 cp "work0700/repo/research/20261230-2000/vertex-delta-1.0625-$m.npz" "$b/vertex-delta-$m.npz"
done
cp "$R/material-composed-selected2100.json" work2100interp/
python "$R/independent-chart-visual2130.py"
pids=()
for m in fixed slide;do python "$R/ideal-owner-render2130.py" "$m" 1.0546875 & pids+=("$!");done
for p in "${pids[@]}";do wait "$p";done
python "$R/prepare-ideal-display2130.py"

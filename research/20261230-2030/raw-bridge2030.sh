#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
D=work2030advance
a=$1;b=$2;x=$3
for m in fixed slide;do
 python $D/bridge-predict2030.py "$a" "$b" "$x" "$m" > "$D/bridge-$x-$m.log" 2>&1
 python $D/eval-advance2000.py "$m" bridge "$x" >> "$D/bridge-$x-$m.log" 2>&1 &
 pids+=("$!")
done
for p in "${pids[@]}";do wait "$p";done
# Link partition artifacts, never change original source.
for f in "$D"/expanded-source/*;do ln -sfn "$(realpath "$f")" "$D/bridge-pose-$x/$(basename "$f")";done
(cd work0700/repo; python ../../$D/metrics-mid1830.py "$x" bridge) > "$D/metrics-$x.log" 2>&1
pids=()
for m in fixed slide;do
 (cd work0700/repo; python ../../$D/neighbor-mid1830.py "$m" "../../$D/bridge-pose-$x" compact "bridge-$x-$m" "$x") > "$D/neighbor-$x-$m.log" 2>&1 &
 pids+=("$!")
done
for p in "${pids[@]}";do wait "$p";done

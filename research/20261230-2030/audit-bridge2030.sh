#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
A=work2030advance
x=$1
D=work2030a${x/./_}
P=$D/prism-pose-$x
(cd work0700/repo; python ../../$D/metrics-mid1830.py "$x" prism) > "$D/metrics.log" 2>&1
# Distinct input files for contact and neighbor avoid concurrent same-file truncation.
# neighbor and native both tag prism-mode in historically separate channels.
# Run neighboring checks first, concurrently with independent source and material already recorded.
pids=()
for m in fixed slide;do
 (cd work0700/repo; python -u ../../$D/neighbor-mid1830.py "$m" "../../$P" compact "prism-$m" "$x") > "$D/neighbor-$m.log" 2>&1 &
 pids+=("$!")
 python "$A/independent-eval2030.py" "$A" bridge "$m" "$x" "$D/vertex-delta-$m.npz" "$D/independent-pose-$x" > "$D/independent-$m.log" 2>&1 &
 pids+=("$!")
done
for p in "${pids[@]}";do wait "$p";done
pids=()
for m in fixed slide;do
 (cd work0700/repo; python -u ../../$D/contact-mid1900.py "$m" "../../$P" compact "prism-$m") > "$D/contact-$m.log" 2>&1 &
 pids+=("$!")
 (cd work0700/repo; python -u ../../$D/bone-fast2030.py "$m" compact "$x" "../../$P") > "$D/bone-$m.log" 2>&1 &
 pids+=("$!")
done
for p in "${pids[@]}";do wait "$p";done
pids=()
for m in fixed slide;do
 ln -sfn "$m-decoded-bone-fast2000.json" "$P/$m-decoded-bone1200.json"
 python "$D/ideal1930.py" "$m" "$D" prism "$x" > "$D/ideal-$m.log" 2>&1 &
 pids+=("$!")
done
for p in "${pids[@]}";do wait "$p";done
python "$D/verify-endpoint2000.py"
